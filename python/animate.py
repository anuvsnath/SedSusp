#!/usr/bin/env python3
"""Make a side-view GIF (x-z, moving with the cloud) from one or more output files.

  python animate.py run1.txt run2.txt --labels "St = 0" "St = 2" -o compare.gif
"""
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter


def load(path):
    a = np.loadtxt(path)
    n = int(open(path).readline().split("=")[1])
    return a[::n, 0], a[:, 1:4].reshape(-1, n, 3)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--labels", nargs="*")
    ap.add_argument("-o", "--output", default="cloud.gif")
    ap.add_argument("--half-width", type=float, default=3)
    ap.add_argument("--fps", type=int, default=10)
    args = ap.parse_args()

    runs = [load(f) for f in args.files]
    labels = args.labels or args.files
    w = args.half_width
    fig, axes = plt.subplots(1, len(runs), figsize=(3.2 * len(runs), 4.6), dpi=80, squeeze=False)
    dots = []
    for ax, (_, x) in zip(axes[0], runs):
        colour = np.where(x[0, :, 0] < 0, "tab:red", "tab:blue")   # shows mixing
        dots.append(ax.scatter(x[0, :, 0], x[0, :, 2], s=3, c=colour, linewidths=0))
        ax.set_xlim(-w, w)
        ax.set_ylim(-w, 2 * w)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])

    def frame(k):
        for ax, dot, (t, x), label in zip(axes[0], dots, runs, labels):
            c = np.median(x[k], axis=0)          # follow the main body, not the tail
            dot.set_offsets(x[k][:, [0, 2]] - c[[0, 2]])
            ax.set_title(f"{label}\nt = {t[k]:.0f}", fontsize=10)

    fig.tight_layout()
    fig.subplots_adjust(top=0.9)
    FuncAnimation(fig, frame, frames=min(len(t) for t, _ in runs)).save(
        args.output, writer=PillowWriter(fps=args.fps))


if __name__ == "__main__":
    main()
