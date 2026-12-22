"""Slices through the body: density and field strength in the planes along and across B.

usage: plot_moon.py field-00003.dat out.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm, TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from umbra_io import Snapshot

BLUES = LinearSegmentedColormap.from_list("d", ["#f4f8fd", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
BWR = LinearSegmentedColormap.from_list("b", ["#1c5cab", "#86b6ef", "#ffffff", "#f3a08c", "#b3261e"])


def main(path, out):
    s = Snapshot(path)
    j0, k0 = len(s.y) // 2, len(s.z) // 2
    mid = lambda a, ax, m: 0.5 * (np.take(a, m - 1, ax) + np.take(a, m, ax))  # the plane lies between two cells
    ro = s["ro"]
    b = np.sqrt(s["bx"] ** 2 + s["by"] ** 2 + s["bz"] ** 2)
    b0 = b[0, 0, 0]
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.6), sharex=True, sharey=True, layout="constrained")
    ext_z = (s.x[0] - s.dx / 2, s.x[-1] + s.dx / 2, s.z[0] - s.dx / 2, s.z[-1] + s.dx / 2)
    ext_y = (*ext_z[:2], s.y[0] - s.dx / 2, s.y[-1] + s.dx / 2)
    planes = [("x–z plane (contains B)", 1, j0, ext_z, "z"), ("x–y plane (across B)", 2, k0, ext_y, "y")]
    for c, (name, ax, m, ext, lab) in enumerate(planes):
        im0 = axes[0, c].imshow(mid(ro, ax, m).T, origin="lower", extent=ext, cmap=BLUES, norm=LogNorm(1e-2, 1.5))
        im1 = axes[1, c].imshow((mid(b, ax, m) / b0).T, origin="lower", extent=ext, cmap=BWR,
                                norm=TwoSlopeNorm(1.0, 0.5, 1.5))
        axes[0, c].set_title(name, fontsize=11)
        for a in axes[:, c]:
            a.set_ylabel(f"{lab} / R")
            a.add_patch(plt.Circle((0, 0), 1, fc="none", ec="#404040", lw=1))
        axes[1, c].set_xlabel("x / R (downstream)")
    fig.colorbar(im0, ax=axes[0], label="density / upstream", extend="both")
    fig.colorbar(im1, ax=axes[1], label="|B| / upstream", extend="both")
    fig.suptitle(f"UMBRA  t = {s.t:.2f} R/U,  dx = {s.dx:.3f} R", fontsize=11, x=0.01, ha="left")
    fig.savefig(out, dpi=130, facecolor="white")


if __name__ == "__main__":
    main(*sys.argv[1:3])
