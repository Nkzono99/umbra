#!/usr/bin/env python3
"""Verification of UMBRA against exact solutions, symmetries and OpenMHD.

    python3 tests/run_tests.py --work DIR [--launch "srun --exact -n {n}"] [--jobs 16]
                               [--openmhd field-00001.dat] [--only NAME ...]

Every case is a separate small run; cases run side by side (--jobs ranks at a time).
--openmhd: output 1 of OpenMHD 3D_basic (32x32x64 cells, one rank) for the loop problem.
"""
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import fluxes
import inputs
import states
from harness import ARGS, MOON, NAMES, Snapshot, box, cyc, line, nml, run, side_by_side, worst, SLOTS


# ---------------------------------------------------------------- cases
def loop():
    """The solver is OpenMHD's: same fields as the published code on its loop problem."""
    s = run("loop", dict(grid=dict(n=[32, 32, 64], lo=[-0.5, -0.5, -1.0], xmax=0.5), time=dict(tend=0.15),
                         scheme=dict(common_bn=False), problem_type=dict(problem="loop")))(1)
    if not ARGS.openmhd:
        return None, "no --openmhd reference"
    r = Snapshot(ARGS.openmhd)
    e = worst(s, r)
    return e < 1e-13 and abs(s.t - r.t) < 1e-15, f"max |difference| = {e:.1e} at t = {s.t:.4f}"


def alfven_case(axis, m):
    s = run(f"alfven-{axis}-{m}", dict(grid=box(axis, m), time=dict(tend=1.0, dtout=0.5, cfl=0.3),
            scheme=dict(limiter_type=3), problem_type=dict(problem="alfven", axis=axis)))(2)
    n, p, q = cyc(axis)
    c = [s.x, s.y, s.z][axis - 1]
    ph = 2 * np.pi * (c + s.t)
    b = ["bx", "by", "bz"]
    ep = np.abs(line(s, b[p], axis) - 0.1 * np.sin(ph)).mean()
    eq = np.abs(line(s, b[q], axis) - 0.1 * np.cos(ph)).mean()
    return (ep + eq) / 2


def alfven():
    """Circularly polarized Alfven wave after one period: second order in every direction."""
    ms = (16, 32, 64)
    keys = [(a, m) for a in (1, 2, 3) for m in ms]
    with ThreadPoolExecutor(9) as ex:
        e = dict(zip(keys, ex.map(lambda k: alfven_case(*k), keys)))
    order = [np.log2(e[a, 32] / e[a, 64]) for a in (1, 2, 3)]
    same = max(abs(e[a, m] - e[1, m]) / e[1, m] for a in (2, 3) for m in ms)
    errs = ", ".join(f"{e[1, m]:.2e}" for m in ms)
    return min(order) > 1.7 and same < 1e-6, f"L1 errors {errs}; order {min(order):.2f}; x/y/z differ by {same:.0e}"


def briowu_case(axis, m):
    g = dict(grid=dict(box(axis, m), bc_lo=["outflow"] * 3, bc_hi=["outflow"] * 3),
             time=dict(tend=0.1, dtout=0.1, cfl=0.3), scheme=dict(gamma_gas=2.0),
             problem_type=dict(problem="shocktube", axis=axis))
    return run(f"briowu-{axis}-{m}", g)(1)


def shocktube():
    """Brio-Wu: the three directions agree, and the error falls towards a 1600-cell solution."""
    keys = ((1, 200), (2, 200), (3, 200), (1, 400), (1, 1600))
    with ThreadPoolExecutor(5) as ex:
        sx, sy, sz, s4, ref = ex.map(lambda k: briowu_case(*k), keys)
    rho = [line(s, "ro", a) for s, a in ((sx, 1), (sy, 2), (sz, 3))]
    same = max(np.abs(rho[0] - r).max() for r in rho[1:])
    fine = line(ref, "ro", 1)
    e = [np.abs(line(s, "ro", 1) - fine.reshape(len(s.x), -1).mean(1)).mean() for s in (sx, s4)]
    text = f"L1(rho) {e[0]:.2e} -> {e[1]:.2e} (200 -> 400 cells); x/y/z differ by {same:.0e}"
    return same < 1e-10 and e[1] < 0.65 * e[0], text


def decay_case(axis, m, step, eta=5.0):
    """Amplitude of a diffusing wave: measured, theory of the scheme, exact. step = eta k^2 dt."""
    k2, dx = 4 * np.pi**2, 1.0 / m
    dt = step / (eta * k2)
    g = dict(grid=box(axis, m), time=dict(tend=0.01, dtout=0.005, cfl=dt / dx),
             problem_type=dict(problem="decay", axis=axis), obstacle=dict(rm_body=1 / eta))
    s = run(f"decay-{axis}-{m}-{step}", g)(2)
    n, p, q = cyc(axis)
    b = ["bx", "by", "bz"]
    amp = np.sqrt(line(s, b[p], axis) ** 2 + line(s, b[q], axis) ** 2).mean()
    # one RKL1 step multiplies the wave by the Legendre polynomial P_s(1 - 2 lam dt/(s^2+s)),
    # lam = eta (2 sin(k dx/2)/dx)^2 for the compact second difference
    lam = eta * (2 * np.sin(np.pi / m) / dx) ** 2
    stages = max(1, int(np.ceil(0.5 * (np.sqrt(1 + 32 * eta * dt / dx**2) - 1))))
    factor = np.polynomial.legendre.legval(1 - 2 * lam * dt / (stages**2 + stages), [0] * stages + [1])
    return amp, factor ** round(s.t / dt), np.exp(-eta * k2 * s.t), stages


def decay():
    """Diffusion in a solid: the scheme's own amplification factor, and the exact decay for small steps."""
    keys = [(1, 16, 0.2), (1, 32, 0.2), (1, 64, 0.2), (2, 32, 0.2), (3, 32, 0.2), (1, 64, 0.02)]
    with ThreadPoolExecutor(len(keys)) as ex:
        r = list(ex.map(lambda k: decay_case(*k), keys))
    e = max(abs(amp / theory - 1) for amp, theory, _, _ in r)
    amp, _, exact, _ = r[-1]
    stages = ", ".join(str(x[3]) for x in r[:3])
    return e < 1e-10 and abs(amp / exact - 1) < 0.01, \
        f"scheme theory to {e:.0e} ({stages} stages at 16, 32, 64 cells); small steps: {amp / exact - 1:+.2%} of exp(-eta k^2 t)"


def uniform():
    """No body: inflow and outflow boundaries leave an oblique uniform wind alone."""
    s = run("uniform", dict(MOON, wind=dict(b_nt=[3.0, 2.0, 3.5]), obstacle=dict(body=False)))(2)
    e = max(float(np.ptp(s[k])) for k in NAMES)
    return e < 1e-12, f"max spread {e:.1e} at t = {s.t:.2f}"


def ranks():
    """Any number of ranks, cut equally or by the work, gives the same bits; a restart continues the same run."""
    cuts = [(1, MOON), (8, dict(MOON, grid=dict(MOON["grid"], np=[2, 2, 2]))), (7, MOON), (16, MOON)]
    with ThreadPoolExecutor(len(cuts)) as ex:
        a, *others = ex.map(lambda c: run(f"moon-{c[0]}", c[1], c[0])(2), cuts)
    e = max(worst(a, b) for b in others)
    run("moon-r", dict(MOON, time=dict(MOON["time"], tend=1.05)), 1)
    c = run("moon-r", dict(MOON, time=dict(MOON["time"], restart=1)), 1, keep=True)(2)
    r = worst(a, c)
    return e == 0.0 and r < 1e-12, f"7, 8 and 16 ranks vs 1: {e:.1e}; restart vs continuous: {r:.1e}"


def symmetry():
    """Flow along x, B along z: mirror symmetry in y and in z."""
    s = run("moon-s", MOON)(2)
    e = max(float(np.abs(s[k] - s[k][:, ::-1]).max()) for k in ("ro", "pr", "vx", "bz"))
    f = max(float(np.abs(s[k] - s[k][:, :, ::-1]).max()) for k in ("ro", "pr", "vx", "bz"))
    return max(e, f) < 1e-9, f"y: {e:.1e}, z: {f:.1e}"


def layer():
    """Periodic box: the outermost layer of a snapshot repeats the cells of the other side, edges and corners too."""
    s = run("layer", dict(grid=dict(n=[16, 16, 32], lo=[-0.5, -0.5, -1.0], xmax=0.5), time=dict(tend=0.1),
                          problem_type=dict(problem="loop")), 7)(1)
    raw = np.asarray(s._data)
    same = np.array_equal(raw, np.pad(raw[:, 1:-1, 1:-1, 1:-1], ((0, 0), (1, 1), (1, 1), (1, 1)), mode="wrap"))
    return same, "repeats" if same else "differs"


def output():
    """A standard output that takes nothing for 6 s: the calculation goes on, and no line is lost."""
    d = ARGS.work / "output"
    d.mkdir(parents=True, exist_ok=True)
    steps = 2000   # about 250 kB of lines, more than a pipe holds
    (d / "input.nml").write_text(nml(dict(grid=box(1, 16), time=dict(tend=1e9, dtout=0.0, step_max=steps, log_every=1),
                                          problem_type=dict(problem="alfven", axis=1))))
    with SLOTS:
        subprocess.run(shlex.split(ARGS.launch.format(n=1)) + ["sh", "-c", f"'{ARGS.exe}' input.nml | (sleep 6; cat) > run.log"],
                       cwd=d, timeout=600, check=True)
    lines = (d / "run.log").read_text().splitlines()
    seen = [int(x.split()[1]) for x in lines if x.startswith(" step")]
    wall = float(next(x for x in lines if x.startswith(" done:")).split("wall [s]")[1].split()[0])
    return seen == list(range(steps + 1)) and wall < 3, f"{len(seen)} of {steps + 1} lines, calculation {wall:.2f} s"


def checked():
    """The debug build (bounds, floating-point traps) runs every solver, limiter and kind of boundary."""
    if not ARGS.exe_debug.exists():
        return None, "no debug build"
    short = dict(MOON["time"], tend=0.6, dtout=0.25)
    cube = dict(n=[24, 20, 22], lo=[-3.0, -2.5, -2.75], xmax=3.0)
    cases = [("moon-d", dict(MOON, time=short), 8), ("moon-d-periodic", dict(MOON, time=short, grid=cube), 3)]
    cases += [(f"moon-d-{f}{k}", dict(MOON, time=short, scheme=dict(MOON["scheme"], flux_type=f, limiter_type=k, time_type=f % 2)), 2)
              for f, k in ((0, 0), (1, 2), (2, 3), (4, 4))]
    cases += [("loop-d", dict(grid=box(1, 16, 8), time=dict(tend=0.1), scheme=dict(common_bn=False), problem_type=dict(problem="loop")), 5)]
    side_by_side(lambda name, g, r: run(name, g, r, exe=ARGS.exe_debug), cases)
    run("moon-d", dict(MOON, time=dict(short, tend=0.8, restart=1)), 5, exe=ARGS.exe_debug, keep=True)
    return True, f"{len(cases) + 1} runs without a run-time error"


CASES = [loop, alfven, shocktube, decay, uniform, ranks, symmetry, layer, output, checked, *states.CASES, *fluxes.CASES, *inputs.CASES]


def guarded(f):
    try:
        return f()
    except Exception as err:  # a failed run is a failed test, the others go on
        return False, f"{type(err).__name__}: {err}"


def main():
    todo = [f for f in CASES if not ARGS.only or f.__name__ in ARGS.only]
    with ThreadPoolExecutor(len(todo)) as ex:
        results = list(ex.map(guarded, todo))
    for f, (ok, text) in zip(todo, results):
        mark = "skip" if ok is None else "ok  " if ok else "FAIL"
        print(f"{mark}  {f.__name__:10s} {text}")
    return any(ok is False for ok, _ in results)


if __name__ == "__main__":
    sys.exit(main())
