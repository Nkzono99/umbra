"""Cases that start from a given state: conservation, symmetries, exact jumps, floors, the body, the diffusion."""
import numpy as np

from harness import (ARGS, GAMMA, MOON, NAMES, Snapshot, begin, box, centres, conserved, cyc, full, line, log_of, run,
                     side_by_side, steps, worst)

LOOP = dict(problem_type=dict(problem="loop"))          # nothing of it is left but the periodic box
FLUX = ("LLF", "HLL", "HLLC", "HLLD", "LHLLD")
M, B, EN, RO, PS = slice(0, 3), slice(5, 8), 3, 4, 8


def waves(grid, seed, modes=6):
    """A smooth random field with the period of the box, between about -1 and 1."""
    rng = np.random.default_rng(seed)
    x = np.meshgrid(*centres(grid), indexing="ij")
    dx = (grid["xmax"] - grid["lo"][0]) / grid["n"][0]
    f = 0.0
    for _ in range(modes):
        k = rng.integers(-2, 3, 3)
        f = f + rng.uniform(-1, 1) * np.sin(2 * np.pi * sum(m * c / (n * dx) for m, c, n in zip(k, x, grid["n"])) + rng.uniform(0, 6.28))
    return f / modes


def turbulent(grid, seed=1):
    """Everything varies in all directions; Mach numbers of about one, div B not zero."""
    w = [waves(grid, 100 * seed + i) for i in range(9)]
    return conserved(1 + 0.8 * w[0], [0.3 + 2 * w[1], 2 * w[2], 2 * w[3] - 0.2], [0.5 + 2 * w[4], 2 * w[5], 0.4 + 2 * w[6]],
                     1 + 0.8 * w[7], 0.3 * w[8])


def turn(U):
    """The state after a rotation that takes x to y, y to z and z to x."""
    R = np.transpose(U, (0, 3, 1, 2))
    return np.concatenate([R[[2, 0, 1]], R[3:5], R[[7, 5, 6]], R[8:]])


def mirror(U):
    """The state seen in a mirror across x (B is an axial vector; psi, which B_x drives, changes sign with it)."""
    return U[:, ::-1] * np.array([-1, 1, 1, 1, 1, 1, -1, -1, -1.0])[:, None, None, None]


# ---------------------------------------------------------------- the plasma
def conservation():
    """Periodic box, all solvers, limiters and both time integrations: the sums of mass, momentum, energy and B stay."""
    grid = dict(n=[16, 12, 14], lo=[-0.5, -0.4, -0.3], xmax=0.5)
    U = turbulent(grid)

    def case(flux, limiter, time, own):
        s = steps(f"sums-{flux}{limiter}{time}{own:d}", dict(LOOP, grid=grid, scheme=dict(flux_type=flux, limiter_type=limiter,
                  time_type=time, common_bn=not own)), U, 8, 1 + flux)
        change = (full(s)[:8] - U[:8]).sum((1, 2, 3))
        moved = np.abs(full(s)[:8] - U[:8]).sum((1, 2, 3)).min()
        return np.abs(change).max() / np.abs(U[:8]).sum((1, 2, 3)).max(), moved

    r = side_by_side(case, [(f, (f + t) % 5, t, own) for f in range(5) for t in (0, 1) for own in (False, True)])
    e, moved = max(x[0] for x in r), min(x[1] for x in r)
    return e < 1e-13 and moved > 1, f"{len(r)} schemes, 8 steps: largest change of a sum {e:.0e} of it"


def directions():
    """The scheme knows no direction: a turned or mirrored state stays the turned or mirrored state."""
    grid = dict(n=[12, 14, 16], lo=[-0.5, -0.5, -0.5], xmax=0.5)
    turned = dict(grid, n=[16, 12, 14], xmax=-0.5 + 16 / 12)
    U = turbulent(grid, 2)

    def case(flux, limiter):
        def go(tag, g, state):
            return full(steps(f"turn-{flux}{limiter}{tag}", dict(LOOP, grid=g, scheme=dict(flux_type=flux, limiter_type=limiter)), state, 5))
        a, b, c = side_by_side(go, [("", grid, U), ("t", turned, turn(U)), ("m", grid, mirror(U))])
        return np.abs(b - turn(a)).max(), np.abs(c - mirror(a)).max(), np.abs(a - U).max()

    r = side_by_side(case, [(f, f) for f in range(5)] + [(3, 1)])
    t, m, moved = (max(x[0] for x in r), max(x[1] for x in r), min(x[2] for x in r))
    return max(t, m) < 1e-12 and moved > 0.05, f"5 steps, turned: {t:.0e}, mirrored: {m:.0e}"


def jumps():
    """Discontinuities at rest that a solver resolves exactly do not change at all."""
    kinds = {                                      # (v, b, ro, p) on the two sides, first component normal
        "contact": (((0, 0.3, -0.2), (0.75, 0.5, -0.4), 1.0, 1.0), ((0, 0.3, -0.2), (0.75, 0.5, -0.4), 0.2, 1.0)),
        "tangential": (((0, 0.3, -0.2), (0, 0.5, -0.4), 1.0, 1.0), ((0, -0.6, 0.5), (0, -0.3, 0.9), 0.2, 1.0 + 0.205 - 0.45)),
        "alfven+": (((1, 0.6, 0.0), (1, 0.6, 0.0), 1.0, 0.5), ((1, 0, 0.6), (1, 0, 0.6), 1.0, 0.5)),
        "alfven-": (((-1, 0.6, 0.0), (1, -0.6, 0.0), 1.0, 0.5), ((-1, 0, 0.6), (1, 0, -0.6), 1.0, 0.5)),
    }
    exact = {"contact": (2, 3, 4), "tangential": (3, 4), "alfven+": (3, 4), "alfven-": (3, 4)}

    def case(kind, flux, axis):
        grid = box(axis, 32)
        right = np.moveaxis(np.broadcast_to(np.arange(32) >= 16, (2, 2, 32)), 2, axis - 1)
        a, b = kinds[kind]
        pick = [np.where(right, r, l) for l, r in zip((*a[0], *a[1], a[2], a[3]), (*b[0], *b[1], b[2], b[3]))]
        v, f = [None] * 3, [None] * 3
        for i, c in enumerate(cyc(axis)):
            v[c], f[c] = pick[i], pick[3 + i]
        U = conserved(pick[6], v, f, pick[7])
        s = steps(f"jump-{kind}-{flux}{axis}", dict(LOOP, grid=grid, scheme=dict(flux_type=flux)), U, 20)
        return kind, FLUX[flux], np.abs(full(s) - U).max()

    r = side_by_side(case, [(k, f, a) for k, fs in exact.items() for f in fs for a in (1, 2, 3)])
    bad = [f"{k} {f} {e:.0e}" for k, f, e in r if e > 1e-12]
    return not bad, "; ".join(bad) or f"contact, tangential and rotational, 20 steps: change {max(e for *_, e in r):.0e}"


def solvers():
    """Brio-Wu with every solver, limiter and time integration: all go to the same solution."""
    def case(m, **scheme):
        g = dict(grid=dict(box(1, m), bc_lo=["outflow"] * 3, bc_hi=["outflow"] * 3), time=dict(tend=0.1, dtout=0.1),
                 scheme=dict(scheme, gamma_gas=2.0), problem_type=dict(problem="shocktube"))
        return line(run(f"solvers-{m}-" + "".join(str(int(v)) for v in scheme.values()), g)(1), "ro", 1)

    ref = case(1600, flux_type=3, limiter_type=1).reshape(400, -1).mean(1)
    kinds = [dict(flux_type=f, limiter_type=1) for f in range(5)] + [dict(flux_type=3, limiter_type=k) for k in (0, 2, 3, 4)] \
        + [dict(flux_type=3, limiter_type=1, time_type=1), dict(flux_type=3, limiter_type=1, common_bn=False)]
    e = [np.abs(r - ref).mean() for r in side_by_side(lambda k: case(400, **k), kinds)]
    e200 = [np.abs(r - ref.reshape(200, 2).mean(1)).mean() for r in side_by_side(lambda k: case(200, **k), kinds)]
    ratio = max(a / b for a, b in zip(e, e200))
    return max(e) < 0.02 and ratio < 0.75, f"L1(rho) {min(e):.1e} to {max(e):.1e} at 400 cells, at most {ratio:.2f} of that at 200"


# ---------------------------------------------------------------- floors
def floors():
    """Cells below the floors: raised to them, finite, with no more energy than they had or the floors need."""
    rho_min, p_min = 0.01, 0.001
    grid = dict(n=[8, 8, 8], lo=[-0.5] * 3, xmax=0.5)
    ro, p = np.ones((8,) * 3), np.ones((8,) * 3)
    v, b = [np.full((8,) * 3, c) for c in (0.5, 0.2, -0.1)], [np.full((8,) * 3, c) for c in (0.3, 0.1, 0.2)]
    ro[1, 1, 1] = 0.004                                                 # thin
    p[2, 2, 2] = -0.1                                                   # cold
    U = conserved(ro, v, b, p)
    for i, r in ((3, 1e-9), (4, -1e-9), (5, -1e-3), (6, -0.1)):                    # emptied by the fluxes, with momentum left over
        U[:, i, 4, 4] = [1e-3, 0, 0, 0.5 * 0.14 + 0.01, r, 0.3, 0.1, 0.2, 0]
    s = steps("floors", dict(LOOP, grid=grid, scheme=dict(rho_min=rho_min, p_min=p_min)), U, 0)
    W = full(s)
    low = (W[RO] < rho_min * (1 - 1e-14)).sum() + (s["pr"] < p_min * (1 - 1e-14)).sum()
    kept = max(abs(s["vx"][1, 1, 1] - 0.5), abs(s["pr"][1, 1, 1] - 1), abs(s["vx"][2, 2, 2] - 0.5))
    hot = max(s["pr"][i, 4, 4] for i in (3, 4, 5, 6))                      # the cells hold 0.01 besides the field: p <= 0.0067
    still = max(np.abs(s[c][3:7, 4, 4]).max() for c in ("vx", "vy", "vz"))
    rest = np.ones((8,) * 3, bool)
    rest[1, 1, 1] = rest[2, 2, 2] = rest[3:7, 4, 4] = False
    same = np.abs(W - U)[:, rest].max()
    counted = log_of("floors")[0]
    ok = low == 0 and kept < 1e-12 and hot < 0.0067 and still == 0 and same == 0 and counted["floored"] == 6 and np.isfinite(W).all()
    return ok, f"velocity and pressure kept to {kept:.0e}; emptied cells get v = {still:.0e}, p = {hot:.1e} (they hold 6.7e-03); {counted['floored']:.0f} of 6 counted"


def added():
    """The mass that the floors add, by the log: that of both stages, of which the second leaves half or more in the box."""
    grid = dict(n=[16, 12, 14], lo=[-0.5, -0.4, -0.3], xmax=0.5)
    U = turbulent(grid)
    s = steps("added", dict(LOOP, grid=grid, scheme=dict(rho_min=float(np.quantile(U[RO], 0.2)), p_min=0.001)), U, 8, 3)
    first = Snapshot(ARGS.work / "added/data/field-00002.dat")           # the state from which the first step starts
    rows = log_of("added")
    told = np.pi * sum(q["added"] * (q["t"] - p["t"]) for p, q in zip(rows, rows[1:]))
    came = (s["ro"] - first["ro"]).sum() / 16**3
    ok = rows[0]["added"] == 0 and rows[0]["floored"] > 0 and came > 0 and 0.99 * came < told < 2.01 * came
    return ok, f"{told / came:.2f} times the {came / first['ro'].sum() * 16**3:.1%} that the box gains"


# ---------------------------------------------------------------- the body
def staircase(grid):
    x, y, z = centres(grid)
    return x[:, None, None] ** 2 + y[None, :, None] ** 2 + z[None, None, :] ** 2 < 1 - 1e-9


def absorption():
    """A uniform wind that meets the body: the first step absorbs the exact flux into a vacuum, face by face."""
    grid = dict(MOON["grid"])
    s = staircase(grid)
    dx = 0.25

    def exact(te):
        cs = np.sqrt(GAMMA * 2 * te * 1.602176634e-19 / (1.67262192e-27 * 4e5**2))
        total = 0.0
        for axis in range(3):
            for side in (1, -1):                                         # plasma cell, then a solid cell on that side
                faces = (~s & np.roll(s, -side, axis)).sum()
                v = side * (axis == 0)
                w = v if v >= cs else ((GAMMA - 1) * v + 2 * cs) / (GAMMA + 1)
                ro = 1.0 if v >= cs else max(w / cs, 0.0) ** (2 / (GAMMA - 1))
                total += faces * max(w, 0.0) * ro
        return total * dx**2 / np.pi

    def case(te):
        run(f"absorb-{te:.0f}", dict(MOON, time=dict(dtout=0.0, step_max=1, cfl=1e-4, log_every=1), wind=dict(te_ev=te, ti_ev=te)))
        return log_of(f"absorb-{te:.0f}")[-1]["absorbed"] / exact(te) - 1

    e = side_by_side(case, [10.0, 300.0, 3000.0])                         # Mach 6.9, 1.3, 0.4
    return max(np.abs(e)) < 1e-4, "difference " + ", ".join(f"{x:+.0e}" for x in e) + " at Mach 6.9, 1.3 and 0.4"


def budget():
    """Body in a periodic box: the plasma loses the mass the log says, and the sum of B stays."""
    grid = dict(n=[24, 20, 22], lo=[-3.0, -2.5, -2.75], xmax=3.0)
    g = dict(MOON, grid=grid, scheme=dict(), wind=dict(te_ev=200.0, ti_ev=200.0, b_nt=[3.0, 2.0, 3.5]),
             time=dict(tend=0.8, dtout=0.4, log_every=1))
    r = run("budget", g, 5)
    plasma, dx = ~staircase(grid), 0.25
    a, b = r(0), r(2)
    lost = ((a["ro"] - b["ro"]) * plasma).sum() * dx**3
    rows = [x for x in log_of("budget") if x["t"] <= b.t + 1e-5]
    told = np.pi * sum(0.5 * (p["absorbed"] + q["absorbed"]) * (q["t"] - p["t"]) for p, q in zip(rows[1:], rows[2:])) \
        + np.pi * rows[1]["absorbed"] * rows[1]["t"]
    e = max(abs((b[c] - a[c]).sum()) / a["bz"].sum() for c in ("bx", "by", "bz"))
    return abs(told / lost - 1) < 0.01 and e < 1e-12, f"log against loss: {told / lost - 1:+.1%} of {lost:.2f}; sum of B changes by {e:.0e}"


def swapped():
    """The oblique Moon case with y and z exchanged gives the exchanged result."""
    def go(b, r):
        return run(f"swap-{r}", dict(MOON, time=dict(tend=1.05, dtout=1.0), wind=dict(b_nt=b)), r)(1)
    a, b = side_by_side(go, [([3.0, 2.0, 3.5], 5), ([3.0, 3.5, 2.0], 4)])
    pairs = dict(ro="ro", pr="pr", vx="vx", vy="vz", vz="vy", bx="bx", by="bz", bz="by", ps="ps")
    e = max(np.abs(a[k] - b[q].transpose(0, 2, 1)).max() for k, q in pairs.items())
    return e < 1e-9, f"largest difference {e:.1e}"


def centred():
    """Cell centres on the axes, some exactly one radius away: body and wake are still symmetric."""
    grid = dict(MOON["grid"], n=[50, 31, 31], lo=[-3.1] * 3, xmax=6.9)
    s = run("centred", dict(MOON, grid=grid, time=dict(tend=1.05, dtout=1.0)), 4)(1)
    e = [max(np.abs(s[k] - s[k][f]).max() for k in ("ro", "pr", "vx", "bz")) for f in (np.s_[:, ::-1], np.s_[:, :, ::-1])]
    n = int((s.solid() != s.solid()[:, ::-1]).sum())
    return max(e) < 1e-9 and n == 0, f"y: {e[0]:.1e}, z: {e[1]:.1e}; tools/umbra_io.py puts {n} cells on one side only"


# ---------------------------------------------------------------- the diffusion
def curl_curl(B0, eta, dt, dx, s, solid=None):
    """RKL1 steps of dB/dt = -curl(eta curl B) in a periodic box, written with the E field on the faces."""
    part = np.ones(B0.shape[1:]) if solid is None else solid.astype(float)
    def rate(b):
        d = np.zeros_like(b)
        for a in range(3):
            p, q = (a + 1) % 3, (a + 2) % 3
            up = lambda f, axis, n=1: np.roll(f, -n, axis)
            across = lambda f: up(f, a) - f                               # over dx, on the high faces across a
            along = lambda f, c: 0.25 * (up(f, c) - up(f, c, -1) + up(up(f, c), a) - up(up(f, c, -1), a))
            on = 0.5 * (part + up(part, a))                               # eta there: half of it on the surface
            Ep, Eq = on * (along(b[a], q) - across(b[q])), on * (across(b[p]) - along(b[a], p))
            d[p] += Eq - np.roll(Eq, 1, a)                                # -(curl E)_p = d_a E_q - d_q E_a
            d[q] -= Ep - np.roll(Ep, 1, a)
        return d * eta / dx**2
    w = 2 / (s * s + s)
    old, new = B0, B0 + w * dt * rate(B0)
    for j in range(2, s + 1):
        mu, nu = (2 * j - 1) / j, (1 - j) / j
        old, new = new, mu * new + nu * old + mu * w * dt * rate(new)
    return new


def diffusion():
    """A field that varies in all directions, in a solid: the program and an independent curl curl agree."""
    grid = dict(n=[12, 10, 14], lo=[-0.5] * 3, xmax=0.5)
    dx, eta = 1 / 12, 1e5                                                 # so large that nothing else happens in a step
    b = [waves(grid, 40 + i) for i in range(3)]
    U = conserved(1.0, [0.0] * 3, b, 1.0)

    def case(step, ranks):
        dt = step * dx**2 / eta
        name = f"curl-{ranks}"
        s = steps(name, dict(grid=grid, time=dict(cfl=dt / dx), problem_type=dict(problem="decay"), obstacle=dict(rm_body=1 / eta)), U, 2, ranks)
        n = int(log_of(name)[-1]["sts"])
        want = curl_curl(curl_curl(U[B], eta, dt, dx, n), eta, dt, dx, n)
        return np.abs(full(s)[B] - want).max() / np.abs(want - U[B]).max(), n

    r = side_by_side(case, [(0.1, 1), (1.0, 4), (6.0, 7)])
    return max(e for e, _ in r) < 1e-4, ", ".join(f"{e:.0e} ({n} stages)" for e, n in r) + " of the change"


def sphere():
    """The same in the body, with plasma around it: B and, by the change of B^2/2, the energy; the plasma has no time to move."""
    grid = dict(MOON["grid"], n=[16, 14, 18], lo=[-2.0, -1.75, -2.25], xmax=2.0)
    dx, solid = 0.25, staircase(grid)
    b = [waves(grid, 60 + i) for i in range(3)]
    U = conserved(1.0, [0.0] * 3, b, 1.0)
    U[EN] += solid * 0.5                                                  # solid cells get a pressure of their own; not compared

    def case(rm, ranks):
        name = f"sphere-{ranks}"
        s = steps(name, dict(MOON, grid=grid, time=dict(cfl=1e-5), scheme={}, obstacle=dict(body=True, rm_body=rm)), U, 1, ranks)
        n = int(log_of(name)[-1]["sts"])
        want = curl_curl(U[B], 1 / rm, s.t, dx, n, solid)
        heat = 0.5 * ((want**2).sum(0) - (U[B] ** 2).sum(0))
        size = np.abs(want - U[B]).max()
        return np.abs(full(s)[B] - want).max() / size, np.abs(full(s)[EN] - U[EN] - heat)[~solid].max() / np.abs(heat[~solid]).max(), n

    r = side_by_side(case, [(1e-4, 1), (2e-6, 5), (5e-7, 8)])
    return max(max(e, h) for e, h, _ in r) < 2e-3, ", ".join(f"{e:.0e} and {h:.0e} ({n} stages)" for e, h, n in r) + " of the change"


def limiters():
    """Alfven wave with every limiter and both time integrations: the order, and Koren's third-order slopes the best."""
    def case(m, limiter, time):
        s = run(f"wave-{limiter}{time}-{m}", dict(grid=box(1, m), time=dict(tend=1.0, dtout=0.5, cfl=0.2),
                scheme=dict(limiter_type=limiter, time_type=time), problem_type=dict(problem="alfven")))(2)
        return np.abs(line(s, "by", 1) - 0.1 * np.sin(2 * np.pi * (s.x + s.t))).mean()

    kinds = [(1, 0), (2, 0), (3, 0), (4, 0), (3, 1), (4, 1)]
    e = np.array(side_by_side(case, [(m, *k) for m in (32, 64) for k in kinds])).reshape(2, -1)
    order = np.log2(e[0] / e[1])
    text = "; ".join(f"{('minmod', 'MC', 'van Leer', 'Koren')[k - 1]}{' RK2' * t} {x:.1e} ({o:.2f})" for (k, t), x, o in zip(kinds, e[1], order))
    return order.min() > 1.4 and order[1:].min() > 1.7 and e[1, 3] < 0.5 * e[1, 2], text


CASES = [conservation, directions, jumps, solvers, floors, added, absorption, budget, swapped, centred, diffusion, sphere, limiters]
