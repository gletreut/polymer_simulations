"""Random gas of N beads in the cube |x_a| < L/2 - margin, pairwise farther than dmin.

Usage: python make_gas.py N L [--dmin 1.0] [--margin 1.5] [--seed 0] > gas.xyz
"""
import argparse

import numpy as np

p = argparse.ArgumentParser()
p.add_argument("N", type=int)
p.add_argument("L", type=float)
p.add_argument("--dmin", type=float, default=1.0)
p.add_argument("--margin", type=float, default=1.5)
p.add_argument("--seed", type=int, default=0)
args = p.parse_args()

rng = np.random.default_rng(args.seed)
h = 0.5 * args.L - args.margin
x = np.empty((0, 3))
while len(x) < args.N:
    y = rng.uniform(-h, h, 3)
    if len(x) == 0 or np.min(np.sum((x - y) ** 2, axis=1)) > args.dmin**2:
        x = np.vstack([x, y])

print(args.N)
print("Random gas")
for i, (a, b, c) in enumerate(x):
    print(f"{i:d} {a:+.8f} {b:+.8f} {c:+.8f}")
