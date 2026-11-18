# Tests

- `make -C langevin check` builds `bin/check_forces` from `check_forces.cpp` and runs it.
  For each force field it builds a small random configuration and compares the force from
  `energy_force()` with the central difference $-[U(x+\epsilon e)-U(x-\epsilon e)]/(2\epsilon)$,
  $\epsilon = 10^{-6}$, of the energy from the same call. Error $= \max|F-F_{fd}| / \max(\max|F|, 1)$;
  pass if $< 10^{-5}$. Polar classes run in 2D; their "(frozen polarity)" lines are diagnostics
  (not counted) with the polarity vectors held fixed. It also checks that Point/Axis/Plane
  constraints hold to $10^{-12}$ after one `Lang_VVerlet` step.
  `DirectorPair48` is checked on both $F=-\partial U/\partial x$ and $g=-\partial U/\partial n$ ($n \in \mathbb{R}^3$). Two Langevin runs check the
  director dynamics: an interacting cluster ($|n|=1$, $u\cdot n=0$ to $10^{-12}$; $T_\mathrm{rot}/T$ and $T_\mathrm{trans}/T$ within 3%) and free directors at
  $\gamma_r = 0.1$ ($T_\mathrm{rot}/T$ and $3\langle n_z^2\rangle$ within 1.5%). Exit status is nonzero on failure.
- `make -C langevin golden` runs `bin/simu_langevin` on `golden/config.yaml` in a temporary
  directory and compares `thermo.dat` and `positions_final.dat` with the stored copies
  (tolerance $5\cdot 10^{-8}$ on $|\Delta|/\max(|x_\mathrm{ref}|, 1)$, the print precision). `golden/compare.sh --update` regenerates the stored files.
