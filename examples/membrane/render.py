"""Render a director trajectory with PyMOL, headless.

Each bead is a rod along its director n. Beads are grouped into patches (clusters of
beads closer than --rcut); each patch of at least --min-size beads gets its own color,
ranked by size, and smaller clusters are grey. The +n half of a rod has the patch
color, the -n half a darker shade, so the two faces of a membrane stay distinct.

Usage (from the repository root):
    pixi run -e viz pymol -cq examples/membrane/render.py -- <run_dir> <out_dir> [--every K] [--box L]
reads <run_dir>/trajectory/xyz/state*.xyz and <run_dir>/trajectory/director/state*.dat and
writes <out_dir>/frame_*.png.
"""
import argparse
import glob
import os

import numpy as np
from pymol import cmd
from pymol.cgo import CYLINDER

PALETTE = [
    (0.84, 0.19, 0.15), (0.17, 0.42, 0.80), (0.20, 0.63, 0.24), (0.93, 0.55, 0.10),
    (0.55, 0.30, 0.72), (0.10, 0.65, 0.68), (0.85, 0.40, 0.62), (0.60, 0.48, 0.25),
]
GREY = (0.65, 0.65, 0.65)
SHADE = 0.45  # brightness of the -n half


def read_frame(xyz_path, dir_path):
    x = np.loadtxt(xyz_path, skiprows=2)[:, 1:4]
    n = np.loadtxt(dir_path)[:, 1:4]
    return x, n


def patches(x, rcut):
    """Cluster labels, ranked by decreasing cluster size (0 = largest)."""
    d2 = np.sum((x[:, None] - x[None]) ** 2, axis=2)
    adj = d2 < rcut**2
    lab = -np.ones(len(x), int)
    c = 0
    for i in range(len(x)):
        if lab[i] >= 0:
            continue
        stack, lab[i] = [i], c
        while stack:
            k = stack.pop()
            new = np.nonzero(adj[k] & (lab < 0))[0]
            lab[new] = c
            stack.extend(new)
        c += 1
    sizes = np.bincount(lab)
    rank = np.empty(c, int)
    rank[np.argsort(-sizes, kind="stable")] = np.arange(c)
    return rank[lab], np.sort(sizes)[::-1]


def rods(x, n, colors, half_length=0.45, radius=0.28):
    obj = []
    for xi, ni, col in zip(x, n, colors):
        dark = tuple(SHADE * c for c in col)
        obj += [CYLINDER, *(xi - half_length * ni), *xi, radius, *dark, *dark]
        obj += [CYLINDER, *xi, *(xi + half_length * ni), radius, *col, *col]
    return obj


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("out_dir")
    p.add_argument("--every", type=int, default=1, help="render every K-th frame")
    p.add_argument("--width", type=int, default=900)
    p.add_argument("--box", type=float, default=24.0, help="box edge, for a fixed camera")
    p.add_argument("--rcut", type=float, default=1.6, help="patch contact distance")
    p.add_argument("--min-size", type=int, default=10, help="smallest colored patch")
    args = p.parse_args()

    xyz_files = sorted(glob.glob(os.path.join(args.run_dir, "trajectory", "xyz", "state*.xyz")))[:: args.every]
    os.makedirs(args.out_dir, exist_ok=True)

    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("cgo_use_shader", 0)
    cmd.set("depth_cue", 0)
    for k, xyz in enumerate(xyz_files):
        name = os.path.splitext(os.path.basename(xyz))[0]
        x, n = read_frame(xyz, os.path.join(args.run_dir, "trajectory", "director", name + ".dat"))
        lab, sizes = patches(x, args.rcut)
        colors = [PALETTE[l % len(PALETTE)] if sizes[l] >= args.min_size else GREY for l in lab]
        cmd.delete("all")
        cmd.load_cgo(rods(x, n, colors), "membrane")
        # fixed camera on the box, slightly tilted
        h = 0.5 * args.box
        cmd.pseudoatom("c1", pos=[-h, -h, -h])
        cmd.pseudoatom("c2", pos=[h, h, h])
        cmd.orient("c1 or c2")
        cmd.hide("everything", "c1 or c2")
        cmd.turn("x", -25)
        cmd.turn("y", 30)
        cmd.zoom("c1 or c2", 1, complete=1)
        out = os.path.join(args.out_dir, f"frame_{k:04d}.png")
        cmd.png(out, width=args.width, height=args.width, ray=1)
        big = sizes[sizes >= args.min_size]
        print(out, "patches:", big.tolist())


main()
