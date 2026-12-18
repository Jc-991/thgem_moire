"""Diagram of the two warTPC THGEMs and the camera set-up (geometry from thgem.py, published values).

    python3 simulation/thgem_moire/draw_thgem.py --D 850 --d 40

Writes simulation/thgem_moire/output/thgem_diagram_D<D>_d<d>.png (and .pdf).
Panels: (a) front view of one THGEM, (b) hole lattice detail, (c) cross-section through a hole row,
(d) side view of camera + both THGEMs (not to scale).
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Polygon, Rectangle, FancyArrowPatch  # noqa: E402

import thgem as G  # noqa: E402

OUT = Path(__file__).resolve().parent / "output"
CU = "#c8794a"
FR4 = "#d9c27a"


def dim(ax, p0, p1, text, off=(0, 0), fs=9, color="k"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="<->", mutation_scale=9, lw=0.9, color=color))
    ax.text((p0[0] + p1[0]) / 2 + off[0], (p0[1] + p1[1]) / 2 + off[1], text, ha="center", va="center",
            fontsize=fs, color=color, bbox=dict(fc="white", ec="none", pad=1, alpha=0.85))


def front_view(ax):
    R, r = G.BOARD_DIAMETER_MM / 2, G.ACTIVE_DIAMETER_MM / 2
    ax.add_patch(Circle((0, 0), R, fc=FR4, ec="k", lw=1))
    ax.add_patch(Circle((0, 0), r, fc=CU, ec="k", lw=0.8))
    for k in range(G.M4_COUNT):
        t = 2 * np.pi * k / G.M4_COUNT + np.pi / G.M4_COUNT
        ax.add_patch(Circle((G.M4_PCD_MM / 2 * np.cos(t), G.M4_PCD_MM / 2 * np.sin(t)),
                            G.M4_CLEARANCE_MM / 2, fc="white", ec="k", lw=0.6))
    ax.add_patch(Circle((0, 0), G.M4_PCD_MM / 2, fill=False, ls=":", lw=0.7))
    # holes are far too small to draw at this scale: show a dotted texture only
    c = G.hole_centres(4.0, r - 2)
    ax.plot(c[:, 0], c[:, 1], ".", ms=0.6, color="#5a2e12")
    dim(ax, (-R, -R - 12), (R, -R - 12), f"board Ø {G.BOARD_DIAMETER_MM:g} mm")
    dim(ax, (-r, 0), (r, 0), f"active area Ø {G.ACTIVE_DIAMETER_MM:g} mm (drilled)", off=(0, 7))
    ax.text(R * 0.72, -R * 0.95, f"{G.M4_COUNT} × M4 clearance holes\non PCD {G.M4_PCD_MM:g} mm\n(positions schematic)",
            ha="left", va="top", fontsize=8)
    ax.set_xlim(-R - 10, R + 10)
    ax.set_ylim(-R - 22, R + 10)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(a) one THGEM, front view")


def lattice_detail(ax):
    a, hd = G.PITCH_MM, G.HOLE_DIAMETER_MM
    ax.add_patch(Rectangle((-2.2, -1.9), 4.4, 3.8, fc=CU, ec="none"))
    for x, y in G.hole_centres(a, 3.0):
        if abs(x) < 2.0 and abs(y) < 1.7:
            ax.add_patch(Circle((x, y), hd / 2, fc="white", ec="k", lw=0.6))
    b = np.sqrt(3) / 2 * a
    dim(ax, (0, 0), (a, 0), f"pitch {a:g} mm", off=(0, -0.33))
    dim(ax, (-a - hd / 2, b * 2), (-a + hd / 2, b * 2), f"Ø {hd:g} mm", off=(0, 0.33))
    ax.plot([0, a / 2], [0, b], "k--", lw=0.8)
    ax.plot([0, a], [0, 0], "k--", lw=0.8)
    ax.text(0.05, 0.3, "60°", fontsize=8, bbox=dict(fc="white", ec="none", pad=0.5))
    ax.text(0, -1.75, "triangular (hexagonal) lattice, no rim", ha="center", fontsize=8,
            bbox=dict(fc="white", ec="none", pad=1))
    ax.set_xlim(-2.2, 2.2)
    ax.set_ylim(-1.9, 1.9)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(b) hole lattice (front)")


def cross_section(ax):
    a, hd, t = G.PITCH_MM, G.HOLE_DIAMETER_MM, G.THICKNESS_MM
    cu = 0.05  # drawing only: copper thickness is not given in the sources
    x0, x1 = -1.9, 1.9
    ax.add_patch(Rectangle((x0, 0), x1 - x0, t, fc=FR4, ec="none"))
    ax.add_patch(Rectangle((x0, -cu), x1 - x0, cu, fc=CU, ec="none"))
    ax.add_patch(Rectangle((x0, t), x1 - x0, cu, fc=CU, ec="none"))
    for k in range(-2, 3):
        ax.add_patch(Rectangle((k * a - hd / 2, -cu - 0.01), hd, t + 2 * cu + 0.02, fc="white", ec="none"))
    dim(ax, (x1 + 0.15, 0), (x1 + 0.15, t), f"{t:g} mm", off=(0.33, 0))
    dim(ax, (-hd / 2, t + 0.25), (hd / 2, t + 0.25), f"Ø {hd:g}", off=(0, 0.17))
    dim(ax, (a, -0.3), (2 * a, -0.3), f"pitch {a:g}", off=(0, -0.2))
    ax.text(0, -1.0, "FR4 with Cu electrodes; straight holes, no rim\n(Cu thickness not given: drawn schematic)",
            ha="center", fontsize=8)
    ax.set_xlim(-2.1, 2.6)
    ax.set_ylim(-1.35, 1.7)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(c) cross-section through a hole row")


def side_view(ax, D, d):
    # not to scale: horizontal positions compressed so everything fits
    xc, xn, xf = 0.0, 6.0, 7.8
    h = 2.2
    ax.add_patch(Polygon([[xc - 0.9, -0.35], [xc, 0], [xc - 0.9, 0.35]], fc="0.3", ec="k"))
    ax.plot(xc, 0, "ko", ms=3)
    ax.text(xc - 0.5, -0.65, "pinhole camera\n(on axis, ideal)", ha="center", va="top", fontsize=8)
    for x, lab, ha in ((xn, "near THGEM\n(turned by θ)", "right"), (xf, "far THGEM\n(fixed)", "left")):
        ax.add_patch(Rectangle((x, -h), 0.12, 2 * h, fc=FR4, ec="k", lw=0.8))
        ax.text(x + 0.06, h + 0.15, lab, ha=ha, va="bottom", fontsize=8)
    ax.add_patch(Rectangle((xf + 1.0, -h - 0.3), 0.15, 2 * h + 0.6, fc="#fff6c8", ec="k", lw=0.6))
    ax.text(xf + 1.08, -h - 0.45, "uniform\nbacklight", ha="center", va="top", fontsize=8)
    for y in (-1.6, -0.8, 0.8, 1.6):
        ax.plot([xc, xf + 1.0], [0, y * (xf + 1.0) / xn], color="#e0a000", lw=0.6, alpha=0.7)
    ax.plot([xc, xf + 1.0], [0, 0], "k-.", lw=0.6)
    dim(ax, (xc, -h - 1.0), (xn, -h - 1.0), f"D = {D:g} mm (pinhole → near-plate front face)", off=(0, 0.3))
    dim(ax, (xn, -h - 1.0), (xf, -h - 1.0), f"d = {d:g} mm\n(front face → front face)", off=(0, -0.45))
    for x in (xc, xn, xf):
        ax.plot([x, x], [-h - 1.25, -h - 0.1 if x != xc else -0.5], "k:", lw=0.6)
    ax.text(xn + 0.4, 0.2, f"{G.THICKNESS_MM:g} mm thick", fontsize=7, rotation=90)
    ax.set_xlim(-1.6, xf + 1.8)
    ax.set_ylim(-h - 2.0, h + 1.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(d) set-up, side view (not to scale)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--D", type=float, default=850.0)
    ap.add_argument("--d", type=float, default=40.0, help="separation of the two plates' front faces (mm)")
    a = ap.parse_args()
    fig = plt.figure(figsize=(13, 9.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1])
    front_view(fig.add_subplot(gs[0, 0:2]))
    lattice_detail(fig.add_subplot(gs[0, 2]))
    cross_section(fig.add_subplot(gs[1, 0]))
    side_view(fig.add_subplot(gs[1, 1:]), a.D, a.d)
    fig.suptitle("Two warTPC THGEMs (CERN, FR4/Cu): 1 mm thick, Ø0.5 mm holes, 0.8 mm pitch, Ø175 mm active\n"
                 f"Source: {G.SOURCES}", fontsize=11)
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / f"thgem_diagram_D{a.D:g}_d{a.d:g}"
    fig.savefig(stem.with_suffix(".png"), dpi=150, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    print("wrote", stem.with_suffix(".png"))


if __name__ == "__main__":
    main()
