#!/usr/bin/env python3
"""Quick physics checks. Run from the repository root after `make -C cpp`."""
import os
import subprocess
import tempfile
import numpy as np

EXE = os.path.join("cpp", "settle")
OUT = os.path.join(tempfile.mkdtemp(), "out.txt")


def run(args):
    subprocess.run([EXE, *args.split(), f"output={OUT}"], check=True)
    return np.loadtxt(OUT)


a = run("N=1 eps=0.1 method=mobility dt=0.1 tmax=1")
assert np.isclose(a[-1, 6], -5 / (6 * 0.1)), "lone particle: wrong settling speed"

a = run("N=1 dt=0.1 tmax=1")
assert np.all(a[:, 4:] == 0), "lone particle must not push itself"

base = "N=50 method=mobility dt=0.1 tmax=1"
stokes = run(base)
assert np.allclose(run(base + " kernel=oseen Re=1e-9"), stokes, atol=1e-6), "Re->0 limit"

for extra in ("St=0.5", "St=0.5 kernel=oseen Re=0.05", "St=0.5 kernel=rpy"):
    assert np.isfinite(run(f"{base} {extra}")).all(), extra

print("all tests passed")
