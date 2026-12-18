"""Moiré of two warTPC THGEMs seen by an ideal pinhole camera (SIMULATED).

    python3 simulation/thgem_moire/moire_tool.py --D 850 --d 40

Inputs
  --D       pinhole to the camera-facing (front) surface of the near THGEM, along the axis (mm)
  --d       separation of the two THGEMs, front surface to front surface (mm)
  --angles  relative angles θ of the near plate (deg); default: one period, 0 to 60, finer near 0 and 60

Geometry (thgem.py, published warTPC values): 1 mm thick plates, Ø0.5 mm holes on a 0.8 mm triangular
lattice, Ø175 mm active area, no rim. Ideal camera: pinhole on the plate axis, image plane parallel to
the plates, uniform backlight, no blur, no noise, no compression. A ray reaches the camera only if it
passes through a hole at all four plate faces (holes are straight tubes). Pixel values are the
fraction of 3x3 sub-rays per pixel that get through.

All lengths are given in the plane of the near plate's front face (image scale D/f; the image is
rendered directly in these mm, so the scale is exact).

Outputs, in simulation/thgem_moire/output/D<D>_d<d>/
  images/theta_<θ>.png   the camera image for each θ (lossless, 8-bit)
  moire_patterns.png     all views: whole plate (scaled down, so the hole lattice averages out and the
                         moiré remains) and a zoom on the centre where the holes are visible
  wavelengths.csv        measured and calculated moiré wavelengths (see README.txt for each column)
  comparison.png         measured vs calculated, and their ratio
  README.txt             inputs and column definitions

Measured wavelength (no use of the calculated value):
  1. The strongest Fourier peak of the image is a hole lattice; everything is low-passed well below it
     (Gaussian, σ = 0.45 / f_lattice) and resampled.
  2. FFT method: inside the central disc (radius --r-meas), the strongest peak below 0.75 f_lattice is a
     moiré peak; it and the two peaks at ±60° are refined to sub-bin precision by maximising the
     continuous Fourier transform. L_fft = 2 / (√3 |k|), averaged over the three directions.
  3. Spot method: bright moiré spots are local maxima of the image low-passed on the moiré scale
     (σ = 0.1 L_fft; sub-pixel by parabola). For each spot with all neighbours inside the disc, the mean
     distance to its six nearest spots; L_spots is the median. Only meaningful when the moiré is several
     pitches wide: spots_reliable = L ≥ 4 pitches; below that the "spots" are single hole coincidences.

Calculated wavelength:
  Each plate's lattice, projected through the pinhole onto the near front face, has an apparent pitch
  a·D/z, z = depth of the plate's mid-plane (D + t/2 and D + d + t/2). With a1, a2 these pitches and
  θ_eff = θ reduced to [−30°, 30°] (six-fold symmetry):
        L = a1 a2 / sqrt(a1² + a2² − 2 a1 a2 cos θ_eff)
  expected_thin_mm uses the front faces instead (z = D and D + d), i.e. infinitely thin plates.
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont, ImageOps
from scipy import ndimage, optimize
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import thgem as G  # noqa: E402

SQ3 = np.sqrt(3.0)


# ---------------------------------------------------------------- rendering
def in_hole(x, y, angle_deg, pitch, r_hole, r_active):
    """True where (x, y) (mm, in the plate's own plane) is inside a hole of a triangular lattice."""
    t = np.radians(angle_deg)
    c, s = np.float32(np.cos(t)), np.float32(np.sin(t))
    u = x * c + y * s
    v = -x * s + y * c
    b = np.float32(SQ3 * pitch)
    r2 = np.float32(r_hole ** 2)
    inside = None
    for ox, oy in ((0.0, 0.0), (pitch / 2, b / 2)):  # two rectangular sub-lattices
        du = u - ox
        du -= np.float32(pitch) * np.round(du / np.float32(pitch))
        dv = v - oy
        dv -= b * np.round(dv / b)
        k = du * du + dv * dv < r2
        inside = k if inside is None else inside | k
    return inside & (x * x + y * y < np.float32(r_active ** 2))


def render(D, d, theta, px, half, ss, pitch=G.PITCH_MM, hole=G.HOLE_DIAMETER_MM, t=G.THICKNESS_MM,
           active=G.ACTIVE_DIAMETER_MM / 2, far_angle=0.0, chunk=200):
    """Camera image (float, 0..1) on a grid of pixel size px (mm at the near front face)."""
    n = int(round(2 * half / px))
    xs = ((np.arange(n) + 0.5) * px - half).astype(np.float32)
    faces = [(D, theta), (D + t, theta), (D + d, far_angle), (D + d + t, far_angle)]
    offs = ((np.arange(ss) + 0.5) / ss - 0.5) * px
    img = np.empty((n, n), np.float32)
    for r0 in range(0, n, chunk):
        ys = xs[r0:r0 + chunk]
        acc = np.zeros((len(ys), n), np.float32)
        for oy in offs:
            for ox in offs:
                X, Y = np.meshgrid(xs + np.float32(ox), ys + np.float32(oy))
                ok = None
                for z, ang in faces:
                    sc = np.float32(z / D)
                    k = in_hole(X * sc, Y * sc, ang, pitch, hole / 2, active)
                    ok = k if ok is None else ok & k
                acc += ok
        img[r0:r0 + len(ys)] = acc / (ss * ss)
    return img


# ---------------------------------------------------------------- measuring
def fft_peak_list(P, f, mask, n_max=40):
    """Local maxima of power P inside mask, strongest first: arrays (iy, ix)."""
    loc = (P == ndimage.maximum_filter(P, size=5)) & mask
    iy, ix = np.nonzero(loc)
    o = np.argsort(P[iy, ix])[::-1][:n_max]
    return iy[o], ix[o]


def lattice_frequency(img, px, size=1024):
    """Spatial frequency (cycles/mm) of the strongest Fourier peak: a hole lattice."""
    c = img.shape[0] // 2
    h = min(size, img.shape[0]) // 2
    crop = img[c - h:c + h, c - h:c + h].astype(float)
    w = np.outer(np.hanning(2 * h), np.hanning(2 * h))
    P = np.abs(np.fft.fftshift(np.fft.fft2((crop - crop.mean()) * w))) ** 2
    f1 = np.fft.fftshift(np.fft.fftfreq(2 * h, px))
    FX, FY = np.meshgrid(f1, f1)
    F = np.hypot(FX, FY)
    iy, ix = fft_peak_list(P, F, F > 8 / (2 * h * px), 1)
    return float(F[iy[0], ix[0]])


def dft_power(img, xs, kx, ky):
    """|Σ img(x, y) exp(−2πi (kx x + ky y))|², separable."""
    vx = np.exp(-2j * np.pi * kx * xs)
    vy = np.exp(-2j * np.pi * ky * xs)
    return np.abs(vy @ (img @ vx)) ** 2


def measure(img, px, r_meas):
    f_lat = lattice_frequency(img, px)
    sigma = 0.45 / f_lat  # mm
    lp = ndimage.gaussian_filter(img.astype(float), sigma / px)
    step = max(1, int(0.25 / f_lat / px))  # resample: Nyquist 2 f_lat, lattice is not aliased
    lp = lp[step // 2::step, step // 2::step]
    pd_ = px * step
    n = lp.shape[0]
    xs = (np.arange(n) - (n - 1) / 2) * pd_
    X, Y = np.meshgrid(xs, xs)
    R = np.hypot(X, Y)
    w = np.where(R < r_meas, np.cos(np.pi * R / (2 * r_meas)) ** 2, 0.0)
    g = lp - (lp * w).sum() / w.sum()
    gw = g * w
    # coarse FFT, zero-padded
    N = 1 << int(np.ceil(np.log2(4 * n)))
    P = np.abs(np.fft.fftshift(np.fft.fft2(gw, (N, N)))) ** 2
    f1 = np.fft.fftshift(np.fft.fftfreq(N, pd_))
    FX, FY = np.meshgrid(f1, f1)
    F = np.hypot(FX, FY)
    f_lo = 2.0 / r_meas
    band = (F > f_lo) & (F < 0.75 * f_lat)
    iy, ix = fft_peak_list(P, F, band, 1)
    if len(iy) == 0:
        return dict(f_lattice=f_lat)
    k0 = np.array([FX[iy[0], ix[0]], FY[iy[0], ix[0]]])
    df = f1[1] - f1[0]
    ks = []
    for rot in (0, 60, -60):
        t = np.radians(rot)
        kg = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]) @ k0
        # nearest local maximum to the predicted position in the coarse spectrum
        jx, jy = np.argmin(np.abs(f1 - kg[0])), np.argmin(np.abs(f1 - kg[1]))
        r = 6
        sub = P[jy - r:jy + r + 1, jx - r:jx + r + 1]
        my, mx = np.unravel_index(np.argmax(sub), sub.shape)
        start = np.array([f1[jx - r + mx], f1[jy - r + my]])
        res = optimize.minimize(lambda k: -dft_power(gw, xs, k[0], k[1]), start, method="Nelder-Mead",
                                options=dict(xatol=df * 1e-4, fatol=1e-12, maxiter=400,
                                             initial_simplex=[start, start + [df / 2, 0], start + [0, df / 2]]))
        ks.append(res.x)
    ks = np.array(ks)
    Lk = 2 / (SQ3 * np.linalg.norm(ks, axis=1))
    out = dict(f_lattice=f_lat, L_fft=float(Lk.mean()), L_fft_spread=float(Lk.max() - Lk.min()),
               moire_orientation_deg=float(np.degrees(np.arctan2(ks[0, 1], ks[0, 0])) % 60))
    # spot method: local maxima of an image low-passed on the moiré scale (σ = 0.1 L), so that a spot
    # centre does not snap to single hole coincidences
    s_sp = max(sigma, 0.1 * out["L_fft"])
    ls = ndimage.gaussian_filter(img.astype(float), s_sp / px)
    st = max(1, int(min(0.25 / f_lat, s_sp / 2) / px))
    ls = ls[st // 2::st, st // 2::st]
    ps = px * st
    m_ = ls.shape[0]
    xq = (np.arange(m_) - (m_ - 1) / 2) * ps
    XQ, YQ = np.meshgrid(xq, xq)
    RQ = np.hypot(XQ, YQ)
    L0 = out["L_fft"]
    peaks = ((ls == ndimage.maximum_filter(ls, size=max(3, int(0.6 * L0 / ps) | 1))) & (RQ < r_meas - L0)
             & (ls > ls[RQ < r_meas].mean()))
    py, px_ = np.nonzero(peaks)
    keep = (py > 0) & (px_ > 0) & (py < m_ - 1) & (px_ < m_ - 1)
    py, px_ = py[keep], px_[keep]
    if len(py) >= 7:
        def para(lo, c, hi):
            den = lo - 2 * c + hi
            return np.where(den != 0, 0.5 * (lo - hi) / den, 0.0)
        dx = para(ls[py, px_ - 1], ls[py, px_], ls[py, px_ + 1])
        dy = para(ls[py - 1, px_], ls[py, px_], ls[py + 1, px_])
        pts = np.column_stack([xq[px_] + dx * ps, xq[py] + dy * ps])
        dist, _ = cKDTree(pts).query(pts, k=7)
        inner = np.hypot(*pts.T) < r_meas - 2.5 * L0  # spots with all six neighbours inside
        if inner.sum() >= 1:
            m6 = dist[inner, 1:].mean(axis=1)  # mean distance to the six nearest spots
            out.update(L_spots=float(np.median(m6)), L_spots_sd=float(m6.std()), n_spots=int(len(pts)))
    out["spots_reliable"] = bool(L0 >= 4 * G.PITCH_MM)
    return out


# ---------------------------------------------------------------- calculation
def theta_eff(theta):
    r = np.mod(theta, 60.0)
    return np.minimum(r, 60.0 - r)


def expected_L(theta, D, d, t=G.THICKNESS_MM, pitch=G.PITCH_MM, thin=False):
    zn, zf = (D, D + d) if thin else (D + t / 2, D + d + t / 2)
    a1, a2 = pitch * D / zn, pitch * D / zf
    c = np.cos(np.radians(theta_eff(theta)))
    return a1 * a2 / np.sqrt(a1 ** 2 + a2 ** 2 - 2 * a1 * a2 * c)


# ---------------------------------------------------------------- driver
def default_angles():
    return [0, 0.5, 1, 2, 3, 4, 5, 7.5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 52.5, 55, 56, 57, 58, 59, 59.5, 60]


def tag(theta):
    return f"{theta:05.1f}".replace(".", "p")


def one(job):
    D, d, theta, px, half, ss, r_meas, outdir = job
    img = render(D, d, theta, px, half, ss)
    Image.fromarray((img * 255).round().astype(np.uint8)).save(outdir / "images" / f"theta_{tag(theta)}.png")
    m = measure(img, px, r_meas)
    return dict(theta_deg=theta, **m)


def contact_sheet(df, outdir, a, T=300):
    cols = 3
    rows = int(np.ceil(len(df) / cols))
    cw, ch = 2 * T + 30, T + 52
    sheet = Image.new("L", (cols * cw, rows * ch + 46), 255)
    dr = ImageDraw.Draw(sheet)
    try:
        font = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 14)
        big = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 18)
    except OSError:
        font = big = ImageFont.load_default()
    dr.text((8, 10), f"SIMULATED ideal pinhole camera: D = {a.D:g} mm, d = {a.d:g} mm, warTPC THGEMs "
                     f"(0.8 mm pitch, Ø0.5 mm, 1 mm thick). Left: whole plate. Right: centre zoom. Contrast stretched.",
            fill=0, font=big)
    for k, r in enumerate(df.itertuples()):
        x, y = (k % cols) * cw, 46 + (k // cols) * ch
        im = Image.open(outdir / "images" / f"theta_{tag(r.theta_deg)}.png")
        sheet.paste(ImageOps.autocontrast(im.resize((T, T), Image.BOX), cutoff=0.5), (x, y))
        side = float(np.clip(3 * r.expected_mm, 6.0, 60.0))
        hp = int(side / a.px / 2)
        c = im.size[0] // 2
        sheet.paste(ImageOps.autocontrast(im.crop((c - hp, c - hp, c + hp, c + hp)).resize((T, T), Image.BOX)), (x + T + 6, y))
        dr.rectangle((x + T + 6, y, x + T + 112, y + 20), fill=255)
        dr.text((x + T + 10, y + 3), f"{side:.0f} mm wide", fill=0, font=font)
        meas = getattr(r, "L_fft_mm", np.nan)
        dr.text((x + 4, y + T + 4), f"θ = {r.theta_deg:g}°", fill=0, font=font)
        dr.text((x + 4, y + T + 22), f"measured {meas:.3f} mm   calculated {r.expected_mm:.3f} mm", fill=0, font=font)
    sheet.save(outdir / "moire_patterns.png")


def comparison_plot(df, outdir, a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    th = np.linspace(0, 60, 1201)
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(8, 7), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
    ax.plot(th, expected_L(th, a.D, a.d), "k-", lw=1, label="calculated (plate mid-planes)")
    ax.plot(df.theta_deg, df.L_fft_mm, "o", mfc="none", label="measured, FFT")
    ok = df.spots_reliable.astype(bool)
    ax.plot(df.theta_deg[ok], df.L_spots_mm[ok], "x", color="C1", label="measured, spot spacing")
    ax.plot(df.theta_deg[~ok], df.L_spots_mm[~ok], "x", color="0.7", label="spot spacing, L < 4 pitches (not meaningful)")
    ax.set_yscale("log")
    ax.set_ylabel("moiré wavelength L (mm)")
    ax.set_title(f"SIMULATED: D = {a.D:g} mm, d = {a.d:g} mm, warTPC THGEMs")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    bx.axhline(0, color="k", lw=0.8)
    bx.plot(df.theta_deg, 100 * (df.L_fft_mm / df.expected_mm - 1), "o", mfc="none", label="FFT")
    bx.plot(df.theta_deg[ok], 100 * (df.L_spots_mm / df.expected_mm - 1)[ok], "x", color="C1", label="spots")
    bx.set_ylabel("measured / calculated − 1 (%)")
    bx.set_xlabel("relative plate angle θ (deg)")
    bx.set_xticks(range(0, 61, 10))
    bx.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(outdir / "comparison.png", dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--D", type=float, required=True, help="pinhole to near-plate front face (mm)")
    ap.add_argument("--d", type=float, required=True, help="plate separation, front face to front face (mm)")
    ap.add_argument("--angles", type=float, nargs="*", help="relative plate angles (deg)")
    ap.add_argument("--px", type=float, default=0.08, help="pixel size at the near front face (mm)")
    ap.add_argument("--half", type=float, default=90.0, help="half-width of the image (mm)")
    ap.add_argument("--ss", type=int, default=3, help="sub-rays per pixel per axis")
    ap.add_argument("--r-meas", type=float, default=70.0, help="radius of the measured central disc (mm)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    angles = a.angles if a.angles else default_angles()
    outdir = a.out or HERE / "output" / f"D{a.D:g}_d{a.d:g}"
    (outdir / "images").mkdir(parents=True, exist_ok=True)
    jobs = [(a.D, a.d, th, a.px, a.half, a.ss, a.r_meas, outdir) for th in angles]
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(one, jobs))
    df = pd.DataFrame(rows).rename(columns={"L_fft": "L_fft_mm", "L_fft_spread": "L_fft_spread_mm",
                                            "L_spots": "L_spots_mm", "L_spots_sd": "L_spots_sd_mm",
                                            "f_lattice": "f_lattice_per_mm"})
    for c in ("L_fft_mm", "L_spots_mm"):
        if c not in df:
            df[c] = np.nan
    df["spots_reliable"] = df.get("spots_reliable", pd.Series(False, index=df.index)).fillna(False).astype(bool)
    df.insert(1, "theta_eff_deg", theta_eff(df.theta_deg))
    df.insert(2, "expected_mm", expected_L(df.theta_deg, a.D, a.d))
    df.insert(3, "expected_thin_mm", expected_L(df.theta_deg, a.D, a.d, thin=True))
    df["fft_over_expected"] = df.L_fft_mm / df.expected_mm
    df["spots_over_expected"] = df.L_spots_mm / df.expected_mm
    df.insert(0, "simulated", True)
    df.round(5).to_csv(outdir / "wavelengths.csv", index=False)
    contact_sheet(df, outdir, a)
    comparison_plot(df, outdir, a)
    (outdir / "README.txt").write_text(
        f"SIMULATED, not photographed.\nInputs: D = {a.D:g} mm, d = {a.d:g} mm, pixel {a.px:g} mm at the near "
        f"front face, {a.ss}x{a.ss} sub-rays, measured disc radius {a.r_meas:g} mm.\n"
        f"Plates: {G.SOURCES}.\n\n" + __doc__.split("Outputs")[0].split("Inputs")[1].strip() + "\n\nColumns\n"
        "  theta_deg            relative angle of the near plate\n"
        "  theta_eff_deg        θ reduced to 0..30 by the six-fold symmetry\n"
        "  expected_mm          calculated L, plate mid-planes\n"
        "  expected_thin_mm     calculated L, infinitely thin plates at the front faces\n"
        "  L_fft_mm             measured L, FFT method (L_fft_spread_mm: max−min over the 3 directions)\n"
        "  L_spots_mm           measured L, spot spacing (L_spots_sd_mm: spread over spots; n_spots)\n"
        "  spots_reliable       L >= 4 pitches; below that the spot method is not meaningful\n"
        "  f_lattice_per_mm     strongest lattice peak found in the image (sets the low-pass only)\n"
        "  moire_orientation_deg  direction of the first moiré peak, mod 60\n")
    pd.set_option("display.width", 200)
    print(df[["theta_deg", "expected_mm", "L_fft_mm", "L_spots_mm", "fft_over_expected",
              "spots_over_expected"]].round(4).to_string(index=False))
    print(f"\nwrote {outdir} (SIMULATED)")


if __name__ == "__main__":
    main()
