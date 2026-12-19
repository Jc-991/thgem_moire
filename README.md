# THGEM moiré tool (SIMULATED, ideal camera)

A fresh, self-contained tool. It uses no bench photos, no fitted values and nothing from `scripts_claude/` or
the older `simulation/scripts/`. Run from the project folder (`Moire/`).

## 1. Plate geometry — `thgem.py`

warTPC THGEMs, published values:

| Property | Value | Source |
|---|---|---|
| Thickness | 1 mm | arXiv:2611.17389 §2.3.2; Snape thesis §4.4.2 |
| Hole diameter | 0.5 mm | same |
| Pitch | 0.8 mm | same |
| Active (drilled) area | Ø 175 mm | same |
| Board | Ø 215 mm, FR4 with passivated Cu, 12 × M4 on PCD 200 mm | Snape thesis §4.4.2 |
| Layout | triangular (hexagonal) | checked in the project photos (not stated in the sources) |
| Rim | none | assumed (not resolvable in the photos) |

## 2. Diagram — `draw_thgem.py`

```bash
python3 simulation/thgem_moire/draw_thgem.py --D 850 --d 40
```

`output/thgem_diagram_D850_d40.png` / `.pdf`: front view, hole lattice, cross-section, side view of the set-up.

## 3–4. Camera view, measured and calculated wavelength — `moire_tool.py`

```bash
python3 simulation/thgem_moire/moire_tool.py --D 850 --d 40
```

- `D`: pinhole to the near plate's front face. `d`: front face to front face of the two plates.
- Default angles: one period, θ = 0–60°, finer near 0° and 60°. Takes about 6 min on this Mac (25 angles).
- Ideal pinhole on the axis, uniform backlight, no blur/noise/compression; each pixel = fraction of 3×3 rays
  that pass all four plate faces.

Output in `output/D<D>_d<d>/`: `images/theta_*.png`, `moire_patterns.png`, `wavelengths.csv`,
`comparison.png`, `README.txt`. Methods and column definitions are in the script's docstring and the README.txt.

## Interactive animation — `animation/index.html`

Open `simulation/thgem_moire/animation/index.html` in a browser (needs WebGL2; no install), or use the
claude.ai artifact "THGEM moiré explorer" (https://claude.ai/artifact/KWQvivuAEY4QuJGxcbzEB1).

- Side view: drag the **camera** to set D (10–1000 mm; 0 is not possible, the pinhole would sit on the plate); drag **THGEM 1** (front plate) to set d (2–200 mm).
  The camera keeps its distance D to THGEM 1 while you move the plate. D and d can also be typed.
- **Angle bar**: relative angle 0–360°, ±0.1° buttons, and Play (2–45 °/s) to animate the rotation.
- **Camera view**: the same ideal pinhole model as `moire_tool.py`, drawn on the GPU (4×4 rays per pixel);
  the field-of-view slider zooms from the whole plate (190 mm) down to 4 mm, where single holes show.
- **Readout**: measured wavelength from the image, calculated wavelength, their ratio, θ reduced to 0–30°,
  moiré direction, m and the largest wavelength. The measured value greys out while it is being updated.
- Measurement in the page: Gaussian low-pass σ = 0.3 mm on a 512 × 512 grid over the central Ø140 mm, windowed
  FFT, strongest moiré peak and the two at ±60° refined by the continuous Fourier transform. It reports n/a
  when the wavelength is too long for the 70 mm disc (above about 27 mm, e.g. very small d).
- Checked against `moire_tool.py` at D = 850 mm, d = 40 mm: θ = 0, 2, 5, 10, 30, 45° and equivalent angles
  (58°, 123°, 359.5°) agree to the displayed precision, ratio 1.0000.

## Result for D = 850 mm, d = 40 mm (SIMULATED)

| | Measured / calculated |
|---|---|
| FFT method, θ = 0–60° | 1.0000 ± 0.0001 at every angle (L from 17.00 mm at 0°/60° down to 1.504 mm at 30°) |
| Spot spacing, L ≥ 4 pitches | 0.997–1.0004 |

- The pattern repeats with a 60° period and is mirror-symmetric about 30°, as the six-fold lattice requires.
- Peak wavelength at alignment: 17.0 mm = a·D/d (finite because the far plate looks 4.5% smaller).
- The spot method reads up to 0.3% low near 0° and 60°. That comes from the 1 mm plate thickness: at the edge,
  oblique rays are clipped by the hole walls, the image dims outward, and the broad moiré spots shift slightly
  towards the centre. With zero thickness the same measurement gives 16.9996 vs 17.000 mm. The FFT method is
  not affected.
- Below about 4 pitches (θ ≈ 12–48° here) the moiré "spots" are single hole coincidences; only the FFT value
  is meaningful there.
