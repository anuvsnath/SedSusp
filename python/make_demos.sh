#!/bin/sh
# Regenerates the GIFs in docs/images (run from the repository root).
set -e
make -C cpp
mkdir -p runs
C="N=800 eps=0.01 dt=0.25 tmax=240 save_every=16"
cpp/settle $C output=runs/stokes.txt
O="N=800 eps=0.01 dt=0.1 tmax=30 save_every=5"
cpp/settle $O output=runs/stokes_short.txt
cpp/settle $O kernel=oseen inertial_length=1 output=runs/oseen.txt
I="N=800 eps=0.01 dt=0.1 tmax=60 save_every=10"
cpp/settle $I output=runs/stokes_mid.txt
cpp/settle $I St=0.5 output=runs/inertia.txt
python3 python/animate.py runs/stokes.txt --labels "Stokes, St = 0" -o docs/images/cloud_stokes.gif
python3 python/animate.py runs/stokes_short.txt runs/oseen.txt --labels "Stokes" "Oseen wake, l = 1" -o docs/images/stokes_vs_oseen.gif
python3 python/animate.py runs/stokes_mid.txt runs/inertia.txt --labels "St = 0" "St = 0.5" -o docs/images/inertia.gif
