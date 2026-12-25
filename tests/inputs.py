"""Cases about the input: what must be refused, and that a refused run says why."""
import numpy as np

from harness import ARGS, MOON, OPEN, begin, launch, nml, run, side_by_side, steps, worst, Snapshot, full
from states import LOOP, turbulent

SMALL = dict(grid=dict(n=[8, 8, 8], lo=[-0.5] * 3, xmax=0.5), time=dict(tend=0.05, dtout=0.0), scheme=dict(), problem_type=dict(problem="loop"))


def but(group, base=SMALL, **changes):
    return nml(dict(base, **{group: dict(base.get(group, {}), **changes)}))


def refused():
    """Inputs that make no sense stop the run with a message that names the culprit, instead of giving some result."""
    moon = dict(MOON, time=dict(tend=0.05, dtout=0.0))
    near = dict(n=[24, 16, 24], lo=[-3.0, -2.0, -3.0], xmax=3.0)
    bad = {                                                    # name: input, words of the message, ranks
        "group": (nml(moon).replace("&obstacle", "&body"), "body", 1),
        "slash": (nml(moon).rstrip().rstrip("/"), "obstacle", 1),
        "slash-mid": (nml(moon).replace("dtout = 0.0\n/", "dtout = 0.0\n"), "time", 1),
        "twice": (nml(moon) + "&time tend = 1.0 /\n", "time", 1),
        "one-line": (nml(moon).replace("/\n&", "/ &"), "same line", 1),
        "ampersand": (nml(moon).replace("&time", "time"), "not in a group", 1),
        "bare-text": (but("time", outdir="a/b").replace("'a/b'", "a/b"), "same line", 1),
        "mark": ("\ufeff" + nml(moon), "not in a group", 1),
        "dollar": (nml(moon) + "$scheem x = 1 /\n", "not in a group", 1),
        "quote": (but("time", outdir="a/b").replace("'a/b'\n/", "'a/b'\n"), "time", 1),
        "variable": (but("scheme", limiter=2), "scheme", 1),
        "limiter": (but("scheme", limiter_type=5), "limiter_type", 1),
        "flux": (but("scheme", flux_type=5), "flux_type", 1),
        "time": (but("scheme", time_type=2), "time_type", 1),
        "gamma": (but("scheme", gamma_gas=1.0), "gamma_gas", 1),
        "one-floor": (but("scheme", rho_min=0.01), "p_min", 1),
        "cfl": (but("time", cfl=0.0), "cfl", 1),
        "log": (but("time", log_every=0), "log_every", 1),
        "cells": (but("grid", n=[8, 0, 8]), "n ", 1),
        "np-part": (but("grid", np=[2, 0, 0]), "np", 2),
        "np-thin": (but("grid", np=[8, 1, 1]), "np", 8),
        "decay-rm": (nml(dict(SMALL, problem_type=dict(problem="decay"), obstacle=dict(rm_body=0.0))), "rm_body", 1),
        "body-cut": (nml(dict(moon, grid=dict(near, lo=[-3.0, 0.0, -3.0]))), "body", 1),
        "body-near": (nml(dict(moon, grid=dict(near, n=[24, 10, 24], lo=[-3.0, -1.25, -3.0]))), "body", 1),
        "body-between": (nml(dict(moon, grid=dict(n=[8, 7, 7], lo=[-8.0, -7.0, -7.0], xmax=8.0, **OPEN))), "body", 1),
        "body-away": (nml(dict(moon, grid=dict(near, lo=[1.5, -2.0, -3.0], xmax=7.5, **OPEN))), "body", 1),
        "wind": (but("wind", moon, u_kms=0.0), "u_kms", 1),
    }

    def case(name, item):
        text, words, ranks = item
        try:
            code, log = launch(f"bad-{name}", text, ranks, timeout=60)
        except Exception as err:
            return f"{name}: {type(err).__name__}"
        if code == 0 or "done:" in log:
            return f"{name}: accepted"
        said = [x for x in log.splitlines() if x.startswith(" umbra: ")]
        return None if said and words in said[0] else f"{name}: " + (said[0] if said else "no message")

    wrong = [x for x in side_by_side(case, list(bad.items())) if x]
    return not wrong, "; ".join(wrong) or f"{len(bad)} inputs"


def accepted():
    """Free form: groups in any order and case, comments, groups left out."""
    text = ("! a comment with & and /\n &TIME Tend = 0.05, dtout = 0.05 / ! not a group: &\n\n&Problem_Type problem='loop' /\r\n"
            "&GRID n = 8, 10, 12, ! no / here\n\tlo = 3*-0.5, xmax = 0.5\n&end ! &scheem\n&scheme limiter_type = 2 &END\n&wind/")
    (ARGS.work / "free-form/data").mkdir(parents=True, exist_ok=True)
    (ARGS.work / "free-form/data/field-00001.dat").unlink(missing_ok=True)
    code, log = launch("free-form", text)
    if code or "done:" not in log:
        return False, log.strip().splitlines()[-1][:100]
    s = Snapshot(ARGS.work / "free-form/data/field-00001.dat")
    right = " problem loop" in log and s["ro"].shape == (8, 10, 12) and abs(s.t - 0.05) < 0.03
    return right, f"cells {s['ro'].shape}, t = {s.t:.3f}"


def continued():
    """A snapshot that does not fit the input or is cut short is not continued from."""
    grid = dict(n=[8, 8, 8], lo=[-0.5] * 3, xmax=0.5)
    U = turbulent(grid)

    def case(name, change, cut):
        begin(f"cont-{name}", grid, U)
        f = ARGS.work / f"cont-{name}/data/field-00001.dat"
        if cut:
            f.write_bytes(f.read_bytes()[:-cut])
        code, log = launch(f"cont-{name}", nml(dict(LOOP, grid=dict(grid, **change), time=dict(tend=0.01, dtout=0.0, restart=1))))
        done, said = code == 0 and "done:" in log, [x for x in log.splitlines() if x.startswith(" umbra: ")]
        right = done if name == "same" else not done and code != 0 and any("field-00001.dat" in x for x in said)
        return None if right else f"{name}: " + (said[0] if said else "accepted" if done else "no message")

    kinds = [("same", {}, 0), ("short", {}, 8 * 1000 * 6), ("empty", {}, 10**9),
             ("shifted", dict(lo=[-0.25, -0.5, -0.5], xmax=0.75), 0), ("wider", dict(xmax=1.5), 0), ("cells", dict(n=[8, 8, 4]), 0)]
    wrong = [x for x in side_by_side(case, kinds) if x]
    return not wrong, "; ".join(wrong) or f"{len(kinds) - 1} refused"


def exact_restart():
    """Without floors nothing is lost in a snapshot: a continued run has the same bits, on other ranks too."""
    grid = dict(n=[16, 12, 14], lo=[-0.5, -0.4, -0.3], xmax=0.5)
    U = turbulent(grid)
    a = steps("bits-a", dict(LOOP, grid=grid), U, 6, 2)
    b = steps("bits-b", dict(LOOP, grid=grid), U, 3, 3)
    c = steps("bits-c", dict(LOOP, grid=grid), full(b), 3, 5)
    e = worst(a, c)
    return e == 0, f"6 steps against 3 + 3: {e:.1e}"


def times():
    """The snapshots come at the times that were asked for, to a step, also after a restart."""
    g = dict(MOON, time=dict(tend=1.0, dtout=0.2, log_every=1))
    r = run("times", g, 4)
    n = len(list((ARGS.work / "times/data").glob("field-*.dat")))
    run("times", dict(g, time=dict(g["time"], tend=1.4, restart=3)), 4, keep=True)
    dt = 0.3 * 0.25
    late = [r(i).t - 0.2 * i for i in range(8)]
    return n == 6 and max(map(abs, late)) < dt, f"{n} snapshots, then 2 more; from the times asked for by {min(late):+.3f} to {max(late):+.3f}"


CASES = [refused, accepted, continued, exact_restart, times]
