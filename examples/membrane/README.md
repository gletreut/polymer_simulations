# Solvent-free fluid membrane

Closure of a flat, one-particle-thick membrane disk into a vesicle, with the `DirectorPair48` force field: the model of H. Li and G. Lykotrafitis, *Biophys. J.* **102**, 75 (2012), Eqs. 1–3 and 6.

## Model

Each bead $i$ has a position $x_i$ and a unit director $n_i$, an independent degree of freedom. With $r = |x_j - x_i|$ and $e = (x_j - x_i)/r$, for $r < r_c$:
$$
U = \varepsilon\, \xi^4 (\xi^4 - 2A), \qquad \xi = \frac{r_c - r}{r_c - r_0}, \qquad r_0 = 2^{1/6}\sigma,
$$
$$
A = 1 + \alpha (a - 1), \qquad a = (n_i \times e)\cdot(n_j \times e) = n_i\cdot n_j - (n_i\cdot e)(n_j\cdot e).
$$
Pairs with parallel directors normal to $e$ have $a = 1$ and the deepest well, $-\varepsilon$; misaligned pairs ($A \le 0$) repel. The config gives $r_c = r_0 + w\sigma$ through the well width $w$.

Parameters from the paper: $r_c = 2.6\sigma$ ($w = 1.4775$), $\alpha = 1.55$, $k_BT = 0.22\varepsilon$, $\Delta t = 0.01$. The paper reports a fluid membrane with $D \approx 2.7\cdot 10^{-2}\sigma^2/\tau$ and $\kappa \approx 11\,k_BT$.

This example uses $k_BT = 0.18\varepsilon$, set as `temp: 1` and `eps: 5.556` ($= 1/0.18$). At $0.22\varepsilon$, about a quarter of the beads evaporate and a 1000-bead disk stays flat; at $0.18\varepsilon$ the membrane is still fluid and the vapor is negligible. With $\varepsilon = 6.25$ ($k_BT = 0.16\varepsilon$), the disk stays flat for $10^6$ steps.

## Dynamics

The directors follow inertial Langevin dynamics on the unit sphere, with moment of inertia $I$ (`inertia`, default $1 = m\sigma^2$) and friction rate $\gamma_r$ (`gamma_rot`, default `gamma`):
$$
I\,\dot u = P_n g - I\gamma_r u + \sqrt{2 I \gamma_r k_BT}\, P_n \eta - I|u|^2 n, \qquad u = \dot n,\quad g = -\partial U/\partial n,\quad P_n = 1 - n n^T.
$$
The velocity-Verlet step updates $u$ like the translational velocities, projects it on the tangent plane, and moves $n$ along the exact geodesic. Equipartition gives $\langle I |u|^2\rangle = 2k_BT$. The paper uses Nosé–Hoover instead: the statics agree, the dynamics do not.

## Run

From this directory, build a flat hexagonal disk of 1000 beads (spacing $r_0$, directors along $+z$) and run $10^6$ steps (about 40 min):
```
mkdir -p run && cd run
pixi run python ../make_disk.py 1000
../../../bin/simu_langevin disk.xyz < ../config.yaml > log.txt
```
The code has no periodic boundaries, so `ConfinementBox` walls close the box. `thermo.dat` gains a fifth column, the rotational kinetic energy, and `trajectory/director/` holds $n$ and $u$ for each frame.

The disk bends into a cup and closes into a hollow vesicle by about $3\cdot 10^5$ steps: 989 beads on a sphere of radius $8.9\sigma$, 11 beads in the vapor, all directors on the same side of the shell.

Render the frames headless with PyMOL (each bead is a rod along $n$, colored by patch, darker on the $-n$ side; pass `--box` if the box is not 48), then a movie:
```
cd ../../..   # repository root
pixi run -e viz pymol -cq examples/membrane/render.py -- examples/membrane/run examples/membrane/run/png
pixi run -e viz ffmpeg -framerate 10 -i examples/membrane/run/png/frame_%04d.png -pix_fmt yuv420p examples/membrane/run/membrane.mp4
```
