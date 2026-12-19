SIMULATED, not photographed.
Inputs: D = 850 mm, d = 40 mm, pixel 0.08 mm at the near front face, 3x3 sub-rays, measured disc radius 70 mm.
Plates: arXiv:2611.17389 Sec. 2.3.2; M. Snape PhD thesis Sec. 4.4.2; layout from project photos.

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

Columns
  theta_deg            relative angle of the near plate
  theta_eff_deg        θ reduced to 0..30 by the six-fold symmetry
  expected_mm          calculated L, plate mid-planes
  expected_thin_mm     calculated L, infinitely thin plates at the front faces
  L_fft_mm             measured L, FFT method (L_fft_spread_mm: max−min over the 3 directions)
  L_spots_mm           measured L, spot spacing (L_spots_sd_mm: spread over spots; n_spots)
  spots_reliable       L >= 4 pitches; below that the spot method is not meaningful
  f_lattice_per_mm     strongest lattice peak found in the image (sets the low-pass only)
  moire_orientation_deg  direction of the first moiré peak, mod 60
