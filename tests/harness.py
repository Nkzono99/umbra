"""Runs of the program for the tests: input files, starting states, launching side by side.

A run can start from any state: `begin` writes it as a snapshot that the program continues from, so the
tests need nothing but the executable. Arrays are indexed [variable][i, j, k], without ghost cells.
"""
import argparse
import re
import shlex
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from umbra_io import NAMES, Snapshot  # noqa: E402

A = argparse.ArgumentParser()
A.add_argument("--work", type=Path, required=True)
A.add_argument("--exe", type=Path, default=ROOT / "build/umbra")
A.add_argument("--exe-debug", type=Path, default=ROOT / "build-debug/umbra")
A.add_argument("--launch", default="mpirun -n {n}")
A.add_argument("--jobs", type=int, default=16)
A.add_argument("--openmhd", type=Path)
A.add_argument("--only", nargs="*")
ARGS = A.parse_args()
ARGS.work = ARGS.work.resolve()
SLOTS = threading.Semaphore(ARGS.jobs)
RESERVE = threading.Lock()
GAMMA = 5 / 3


def val(v):
    if isinstance(v, bool):
        return ".true." if v else ".false."
    if isinstance(v, str):
        return "'" + v + "'"
    if isinstance(v, (list, tuple)):
        return ", ".join(val(x) for x in v)
    return repr(v)


def nml(groups):
    out = []
    for g, d in groups.items():
        out += ["&" + g] + [f"  {k} = {val(v)}" for k, v in d.items()] + ["/"]
    return "\n".join(out) + "\n"


def launch(name, text, ranks=1, exe=None, timeout=600):
    """Run the program on the input `text`; the exit code and the log."""
    d = ARGS.work / name
    (d / "data").mkdir(parents=True, exist_ok=True)
    (d / "input.nml").write_text(text)
    with RESERVE:
        for _ in range(ranks):
            SLOTS.acquire()
    try:
        cmd = shlex.split(ARGS.launch.format(n=ranks)) + [str(exe or ARGS.exe), "input.nml"]
        for _ in range(5):
            with open(d / "run.log", "w") as log:
                code = subprocess.run(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT, timeout=timeout).returncode
            if "Unable to create step" not in (d / "run.log").read_text(errors="replace"):
                break
            time.sleep(3)   # Slurm had not yet taken back the cores of the runs before
    finally:
        for _ in range(ranks):
            SLOTS.release()
    return code, (d / "run.log").read_text(errors="replace")


def run(name, groups, ranks=1, exe=None, keep=False):
    """A run that must end well; gives its snapshots by number."""
    d = ARGS.work / name
    if not keep:
        for f in (d / "data").glob("field-*"):
            f.unlink()
    code, text = launch(name, nml(groups), ranks, exe)
    if code or "done:" not in text:
        raise RuntimeError(f"{name}: exit {code}: " + " | ".join(text.strip().splitlines()[-3:]))
    if list((d / "data").glob("*.part")):
        raise RuntimeError(f"{name}: a snapshot was not finished")
    return lambda i: Snapshot(d / f"data/field-{i:05d}.dat")


def log_of(name):
    """The lines of the log with numbers: one dict per line (step, t, dt, rho_min, floored, added, absorbed, sts)."""
    rows = []
    for x in (ARGS.work / name / "run.log").read_text().splitlines():
        if x.startswith(" step"):
            w = x.split()
            rows.append({k: float(re.sub(r"(\d)([+-]\d{3})$", r"\1E\2", v)) for k, v in zip(w[::2], w[1::2])})   # 1.80+308
    return rows


def side_by_side(f, items):
    with ThreadPoolExecutor(max(1, len(items))) as ex:
        return list(ex.map(lambda x: f(*x) if isinstance(x, tuple) else f(x), items))


# ---------------------------------------------------------------- starting states
def centres(grid):
    """Cell centres (x, y, z) without ghost cells."""
    dx = (grid["xmax"] - grid["lo"][0]) / grid["n"][0]
    return [lo + dx * (np.arange(n) + 0.5) for lo, n in zip(grid["lo"], grid["n"])]


def conserved(ro, v, b, p, ps=0.0, gamma=GAMMA):
    """The nine conserved variables, in the order of the file."""
    ro, *v = np.broadcast_arrays(ro, *v)
    en = 0.5 * ro * sum(c * c for c in v) + 0.5 * sum(np.square(c) for c in b) + p / (gamma - 1)
    return np.array(np.broadcast_arrays(ro * v[0], ro * v[1], ro * v[2], en, ro, *b, ps), dtype=float)


def begin(name, grid, U, t=0.0):
    """Leave the state U as snapshot 1 of the run `name`."""
    d = ARGS.work / name / "data"
    d.mkdir(parents=True, exist_ok=True)
    for f in d.glob("field-*"):
        f.unlink()
    dx = (grid["xmax"] - grid["lo"][0]) / grid["n"][0]
    W = np.zeros((len(NAMES),) + tuple(n + 2 for n in grid["n"]))
    W[:9] = np.pad(U, ((0, 0), (1, 1), (1, 1), (1, 1)), mode="edge")     # the program fills the ghost cells itself
    with open(d / "field-00001.dat", "wb") as f:
        np.array([t], "f8").tofile(f)
        np.array(W.shape[1:], "i4").tofile(f)
        for lo, n in zip(grid["lo"], grid["n"]):
            np.cumsum(np.r_[lo - dx / 2, np.full(n + 1, dx)]).tofile(f)
        W.transpose(0, 3, 2, 1).tofile(f)


def steps(name, groups, U, count, ranks=1, exe=None):
    """The state after `count` steps from U (0: only what the program makes of it before the first step)."""
    begin(name, groups["grid"], U)
    time = dict(groups.get("time", {}), tend=1e9, dtout=1e-12, step_max=count, restart=1, log_every=1)
    return run(name, dict(groups, time=time), ranks, exe, keep=True)(2 + count)


def full(s):
    """The nine conserved variables of a snapshot."""
    return np.array([s[k] for k in NAMES[:9]])


# ---------------------------------------------------------------- grids
def box(axis, m, thin=2, length=1.0):
    n = [thin] * 3
    n[axis - 1] = m
    dx = length / m
    lo = [-dx * thin / 2] * 3
    lo[axis - 1] = -length / 2
    return dict(n=n, lo=lo, xmax=lo[0] + n[0] * dx)


def cyc(axis):
    """Components along (axis, p, q), a cyclic permutation."""
    return [(axis - 1 + s) % 3 for s in range(3)]


def line(s, comp, axis):
    return np.moveaxis(s[comp], axis - 1, 0)[:, 0, 0]


def worst(a, b):
    return max(float(np.abs(a[k] - b[k]).max()) for k in NAMES)


OPEN = dict(bc_lo=["inflow", "outflow", "outflow"], bc_hi=["outflow"] * 3)
MOON = dict(
    grid=dict(n=[40, 24, 24], lo=[-3.0, -3.0, -3.0], xmax=7.0, **OPEN),
    time=dict(tend=2.05, dtout=1.0, log_every=10), scheme=dict(rho_min=0.005, p_min=1e-4),
    problem_type=dict(problem="wind"), wind=dict(b_nt=[0.0, 0.0, 5.0]), obstacle=dict(body=True))
