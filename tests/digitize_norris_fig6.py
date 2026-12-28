"""Read the theory curve of Norris and Bawendi (1996), Fig. 6, from the image stored in the PDF.
Usage: python tests/digitize_norris_fig6.py image.png   (pdfimages -f 5 -l 5 -png norris.pdf im)"""
import sys
import numpy as np
from PIL import Image

ink = np.array(Image.open(sys.argv[1]).convert("L")) > 128
if ink.mean() > 0.5:
    ink = ~ink

# Tick marks, in pixels, found as runs of ink inside the frame
rows = [118.5, 215.5, 312.0, 407.5, 503.5, 599.0, 695.5]      # 3.0 to 1.8 eV
columns = [161.5, 222.0, 282.5, 342.5, 402.0, 462.5, 522.5, 581.5, 641.0, 701.0, 761.0, 821.0, 880.5, 940.0]
to_energy = np.polyfit(rows, 3.0 - 0.2 * np.arange(len(rows)), 1)
to_x = np.polyfit(columns, 0.0004 * np.arange(len(columns)), 1)
print("largest tick misfit: %.4f eV, %.1e per square angstrom" % (
    np.abs(np.polyval(to_energy, rows) - 3 + 0.2 * np.arange(len(rows))).max(),
    np.abs(np.polyval(to_x, columns) - 0.0004 * np.arange(len(columns))).max()))

# Follow the line from right to left. Tall runs of ink are crosses and are skipped
points, last, seen = [], 230.0, 975
for column in range(975, 226, -1):
    ys = np.flatnonzero(ink[125:712, column]) + 125
    groups = np.split(ys, np.flatnonzero(np.diff(ys) > 1) + 1)
    middles = [g.mean() for g in groups if 2 <= len(g) <= 6]
    if middles:
        expected = last + 0.65 * (seen - column)  # the line falls to the left by 0.5 to 0.8
        y = min(middles, key=lambda v: abs(v - expected))
        if abs(y - expected) <= 2.5 + 0.15 * (seen - column):
            points.append((column, y))
            last, seen = y, column
x, energy = np.polyval(to_x, [p[0] for p in points]), np.polyval(to_energy, [p[1] for p in points])
keep = np.ones(len(x), bool)
for _ in range(5):
    curve = np.polyfit(x[keep], energy[keep], 5)
    keep = np.abs(energy - np.polyval(curve, x)) < 0.004
print("columns used: %d, scatter %.4f eV" % (keep.sum(), (energy - np.polyval(curve, x))[keep].std()))
print("radius_nm,energy_eV")
for radius in (1.5, 1.8, 2.35, 2.8, 3.5):
    print("%.2f,%.3f" % (radius, np.polyval(curve, 1 / (10 * radius) ** 2)))
