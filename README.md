# particle-settling

Simulation of **sedimenting, hydrodynamically interacting particles** at zero or small
Reynolds number, with or without particle inertia (Stokes number St).

| Stokes cloud | Effect of a weak-inertia (Oseen) wake | Effect of particle inertia |
|---|---|---|
| ![](docs/images/cloud_stokes.gif) | ![](docs/images/stokes_vs_oseen.gif) | ![](docs/images/inertia.gif) |

## Models

| Option | Meaning |
|---|---|
| `method=direct` | Point particles: each feels the flow of all *other* particles. Frame of an isolated settling particle. |
| `method=mobility` | Mobility matrix (matrix-free BiCGSTAB inversion when St > 0). Laboratory frame. |
| `kernel=stokeslet` | Zero Re point force |
| `kernel=rpy` | Rotne–Prager–Yamakawa, safe for close or overlapping particles |
| `kernel=oseen` | Small finite Re: `inertial_length=l` (wake fixed along gravity) or `Re=...` (wake follows each particle, mobility only) |
| `St=...` | Particle inertia; add `small_st=1` for the first-order expansion v = u − St (u·∇)u |

Units (C++ and `simulate_cloud.m`): length = initial cloud radius R, velocity = initial
settling speed of the cloud. `eps` = particle radius / R. A single particle settles at 5/(6 N eps).
`mobility_matrix.m` and its example use the particle radius and single-particle speed instead.

## Quick start (C++17, OpenMP)

    make -C cpp
    cpp/settle N=800 St=0.5 tmax=60 dt=0.1 output=run.txt
    python3 python/animate.py run.txt -o run.gif      # needs numpy, matplotlib, pillow
    python3 tests/test.py

MPI: `make -C cpp mpi`, then `OMP_NUM_THREADS=1 mpirun -np 4 cpp/settle_mpi N=2000 ...`.
All options and defaults are in `cpp/include/params.hpp`. `input=file.txt` reads initial
positions (three columns). Output columns are `t x y z vx vy vz`. `dt` is in the units above.

Other examples:

    cpp/settle N=500 method=mobility kernel=rpy St=1 tmax=5
    cpp/settle N=500 method=mobility kernel=oseen Re=0.05 St=0.5 tmax=5
    cpp/settle N=1000 a2=1.05 St=0.5 tmax=20           # bidisperse

## MATLAB / Octave

Scripts in `matlab/examples`: `cloud_demo`, `few_particles_mobility`,
`single_particle_near_stokeslet`. The core function is `simulate_cloud.m`.

## Layout

    cpp/include/   vec3, params, kernels (one class each), system (models, solver)
    cpp/main.cpp   initial condition, RK4 time stepping, output
    matlab/        compact MATLAB/Octave version
    python/        animation and demo script (sh python/make_demos.sh)

## Limitations

Point-particle / far-field hydrodynamics: no lubrication, stresslets or walls. Cost grows as N².
The optional repulsion (`repulsion=1`) is very stiff: use a much smaller `dt` and check convergence.
The small-St expansion omits the unsteady term and fails when particles come very close.
`drag_corr=1` scales only the coupling terms, not a particle's own drag; treat it as experimental.

## Citation and licence

If you use this code, please cite it (see `CITATION.cff`, or "Cite this repository" on GitHub).
Released under the MIT licence (`LICENSE`).

## Background reading

- Metzger, Nicolas & Guazzelli (2007), falling clouds of particles in viscous fluids, *J. Fluid Mech.*
- Subramanian & Koch (2008), clusters of sedimenting particles with Oseen interactions, *J. Fluid Mech.*
- Pignatel et al. (2011), a falling cloud of particles at small but finite Reynolds number, *J. Fluid Mech.*
