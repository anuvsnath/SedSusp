# Changes made from original research scripts

**Check any results produced with the original scripts against these.**

|---|---|---|
| No `j ~= i` test, so a particle feels its own force during RK stages. In a test (N=500, dt=0.01) the cloud settled about 31% too fast. | Several Stokeslet and Oseenlet RK4/Adams scripts | Self term always excluded |
| RK4/Adams stages move particle i while all others stay frozen: only first order in time | MATLAB scripts (the C++ RK4 was correct) | All particles advance together |
| Interaction multiplied by both 0.75·eps and 5/(8N), so far too weak | `finite_St_zero_Re_polydisperce.m` | One factor |
| Velocity gradient scaled by (5/(8N))², so the St correction almost vanished | `small_St_settling_stokeslets.m` | Scaled once |
| Points outside the sphere left at the origin (about half of all particles) | `..._ode45.m` | Rejection sampling |
| Conjugate gradient used on a non-symmetric matrix | Finite-Re C++ | BiCGSTAB |
| Offset of 0.01 added to the wake variable | Finite-Re C++ | Exact small-argument limit |
| Repulsion becomes strong attraction on overlap | Mobility codes | Gap has a floor |
| `MPI_Allgather` loses particles if N is not divisible by the process count | `MPI_Guazzelli.cpp` | `MPI_Allgatherv` |
| Wake written with plus signs, i.e. a mirrored (upward force) problem | `zero_stokes_Low_Re_Settling_Oseenlet.m` with `[0,0,1]` | Downward force |
| One St = 1 animation script loads the St = 0.1 data file | an `N0=2000_St=1_0 ... anim.py` copy | Check that figure |

## Not carried over
Adams–Bashforth–Moulton stepping (RK4 used instead), Eigen and Gauss–Seidel options,
the exponential soft repulsion of the finite-St finite-Re script, the dimensional cloud
script, restart-from-workspace, the MPI benchmark and the old plotting scripts.
