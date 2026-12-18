"""warTPC THGEM geometry, from published sources (SIMULATION INPUT, not fitted to any photo).

Sources
  [P] WarTPC paper, arXiv:2611.17389v1, Sec. 2.3.2 "Amplification Stage":
      "Each THGEM is 1 mm thick and has a circular active area 175 mm in diameter, with 0.5 mm-diameter
      holes at a pitch of 0.8 mm."
  [T] M. Snape, PhD thesis, Sec. 4.4.2 "THGEMs and THGEM Holder": FR4 with passivated copper electrodes,
      bought from CERN; same active area, thickness, hole size and pitch; FR4 outer diameter 215 mm;
      twelve M4 clearance holes on a 200 mm pitch-circle diameter.
  [I] Hole layout: triangular (hexagonal, six nearest neighbours), checked by eye in the project photos
      (reference.JPG, raw_image/D_55cm/d_4cm). Not stated in [P] or [T].

Not given by the sources, and how the tool treats it
  - Rim (copper etched back around each hole): none (the photos cannot resolve it, ~1 px).
  - Copper thickness: not modelled (holes are straight round tubes through the full 1 mm).
  - Angular positions of the M4 holes and connection pads: drawn schematically only.
"""
import numpy as np

PITCH_MM = 0.8          # [P][T]
HOLE_DIAMETER_MM = 0.5  # [P][T]
THICKNESS_MM = 1.0      # [P][T]
ACTIVE_DIAMETER_MM = 175.0  # [P][T]
BOARD_DIAMETER_MM = 215.0   # [T]
M4_COUNT = 12               # [T]
M4_PCD_MM = 200.0           # [T]
M4_CLEARANCE_MM = 4.3       # standard M4 clearance; drawing only
LAYOUT = "triangular"       # [I]
RIM_MM = 0.0                # assumption

SOURCES = "arXiv:2611.17389 Sec. 2.3.2; M. Snape PhD thesis Sec. 4.4.2; layout from project photos"


def hole_centres(pitch, radius, angle_deg=0.0):
    """Hole centres (N x 2, mm) of a triangular lattice inside a disc of the given radius."""
    b = np.sqrt(3) * pitch / 2
    n = int(radius / b) + 2
    j, i = np.mgrid[-n:n + 1, -n:n + 1]
    x = (i + 0.5 * (j % 2)) * pitch
    y = j * b
    t = np.radians(angle_deg)
    xr, yr = x * np.cos(t) - y * np.sin(t), x * np.sin(t) + y * np.cos(t)
    keep = xr ** 2 + yr ** 2 <= radius ** 2
    return np.column_stack([xr[keep], yr[keep]])
