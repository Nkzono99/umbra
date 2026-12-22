"""Outer edge of the wake's rarefaction against the fast-mode Mach cone.

A disturbance of a uniform wind (speed 1) cannot leave the stationary fast-mode front that
touches the limb: distance = (1 + x sin m)/cos m with sin m = c_fast(m), the fast speed
normal to that front. usage: check_mach_cone.py field-00002.dat out.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from umbra_io import Snapshot


def mach_angle(cs, va, along_b):
    m = 0.1
    for _ in range(50):
        cos2 = np.cos(m) ** 2 if along_b else 0.0  # angle between the front normal and B
        s = cs**2 + va**2
        m = np.arcsin(np.sqrt(0.5 * (s + np.sqrt(s**2 - 4 * cs**2 * va**2 * cos2))))
    return m


def edge(profile, c, level):
    """Outermost place where the profile leaves 1 by more than `level` (linear interpolation)."""
    d = np.abs(profile - 1)
    i = np.flatnonzero(d > level)
    if not len(i) or i[-1] + 1 >= len(c):
        return np.nan
    i = i[-1]
    return c[i] + (d[i] - level) / (d[i] - d[i + 1]) * (c[i + 1] - c[i])


def main(path, out, gamma=5 / 3):
    s = Snapshot(path)
    ro, p = s["ro"], s["pr"]
    cs = np.sqrt(gamma * p[0, 0, 0] / ro[0, 0, 0])
    va = np.sqrt((s["bx"][0, 0, 0] ** 2 + s["by"][0, 0, 0] ** 2 + s["bz"][0, 0, 0] ** 2) / ro[0, 0, 0])
    j, k = len(s.y) // 2, len(s.z) // 2
    planes = [("x–y plane (across B)", ro[:, j:, k - 1: k + 1].mean(2), s.y[j:], mach_angle(cs, va, False), "y"),
              ("x–z plane (contains B)", ro[:, j - 1: j + 1, k:].mean(1), s.z[k:], mach_angle(cs, va, True), "z")]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True, layout="constrained")
    for a, (name, r, c, m, lab) in zip(ax, planes):
        line = (1 + s.x * np.sin(m)) / np.cos(m)
        for level, shade in ((0.01, "#86b6ef"), (0.03, "#3987e5"), (0.10, "#0d366b")):
            e = np.array([edge(q, c, level) if x > 0.3 else np.nan for q, x in zip(r, s.x)])
            a.plot(s.x, e, color=shade, lw=2)
            i = np.flatnonzero(np.isfinite(e))[-1]
            a.annotate(f"{level:.0%}", (s.x[i], e[i]), xytext=(4, 0), textcoords="offset points", va="center", fontsize=9)
            at = np.argmin(abs(s.x - 5))
            print(f"{name}: x = {s.x[at]:.2f}, density change {level:.0%} at {lab} = {e[at]:.3f}, front at {line[at]:.3f}")
        a.plot(s.x[s.x > 0], line[s.x > 0], "k--", lw=1.2)
        a.annotate(f"fast-mode front, {np.degrees(m):.1f}°", (4.0, (1 + 4.0 * np.sin(m)) / np.cos(m)), xytext=(20, -62),
                   textcoords="offset points", fontsize=9, arrowprops=dict(arrowstyle="-", color="#808080", lw=0.8))
        a.set_title(name, fontsize=11)
        a.set_xlabel("x / R (downstream)")
        a.set_ylabel(f"{lab} / R")
        a.set_xlim(0, s.x[-1] + 0.5)
        a.set_ylim(0.6, 2.6)
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"Where the density first departs from the upstream value (t = {s.t:.1f} R/U, dx = {s.dx:.2f} R)",
                 fontsize=11, x=0.01, ha="left")
    fig.savefig(out, dpi=130, facecolor="white")


if __name__ == "__main__":
    main(*sys.argv[1:3])
