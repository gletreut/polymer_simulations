"""Flat hexagonal disk of N beads in the z = 0 plane, directors along +z, at rest.

Usage: python make_disk.py N [--spacing 1.122462]
writes disk.xyz (positions) and directors.dat (n and u) in the current directory.
"""
import argparse

import numpy as np

p = argparse.ArgumentParser()
p.add_argument("N", type=int)
p.add_argument("--spacing", type=float, default=1.122462, help="lattice spacing, default r0 = 2^(1/6)")
args = p.parse_args()

N, a = args.N, args.spacing
m = int(np.sqrt(N)) + 5
i, j = np.meshgrid(np.arange(-m, m + 1), np.arange(-m, m + 1))
x = np.stack([a * (i + 0.5 * j), a * np.sqrt(3) / 2 * j], -1).reshape(-1, 2)
x = x[np.argsort(np.hypot(*x.T), kind="stable")][:N]
print(f"disk radius: {np.hypot(*x.T).max():.2f}")

with open("disk.xyz", "w") as f:
    f.write(f"{N}\nHexagonal disk\n")
    for k, (xa, ya) in enumerate(x):
        f.write(f"{k} {xa:+.8f} {ya:+.8f} {0.0:+.8f}\n")
with open("directors.dat", "w") as f:
    for k in range(N):
        f.write(f"{k} 0 0 1 0 0 0\n")
