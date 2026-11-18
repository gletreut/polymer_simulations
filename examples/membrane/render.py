"""Render a director trajectory with PyMOL, headless.

Each bead is a rod along its director n: the +n half in red (outer side), the
-n half in blue, so the two faces of a membrane show in two colors.

Usage (from the repository root):
    pixi run -e viz pymol -cq examples/membrane/render.py -- <run_dir> <out_dir> [--every K] [--width W]
reads <run_dir>/trajectory/xyz/state*.xyz and <run_dir>/trajectory/director/state*.dat and
writes <out_dir>/frame_*.png.
"""
import argparse
import glob
import os

import numpy as np
from pymol import cmd
from pymol.cgo import CYLINDER

RED = (0.85, 0.20, 0.15)
BLUE = (0.15, 0.35, 0.85)


def read_frame(xyz_path, dir_path):
    x = np.loadtxt(xyz_path, skiprows=2)[:, 1:4]
    n = np.loadtxt(dir_path)[:, 1:4]
    return x, n


def rods(x, n, half_length=0.45, radius=0.28):
    obj = []
    for xi, ni in zip(x, n):
        a, b = xi - half_length * ni, xi + half_length * ni
        obj += [CYLINDER, *a, *xi, radius, *BLUE, *BLUE]
        obj += [CYLINDER, *xi, *b, radius, *RED, *RED]
    return obj


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("out_dir")
    p.add_argument("--every", type=int, default=1, help="render every K-th frame")
    p.add_argument("--width", type=int, default=900)
    p.add_argument("--box", type=float, default=24.0, help="box edge, for a fixed camera")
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
        cmd.delete("all")
        cmd.load_cgo(rods(x, n), "membrane")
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
        print(out)


main()
