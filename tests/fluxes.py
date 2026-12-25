"""The fluxes against a second implementation, written face by face from the papers.

A single tiny step of first order gives dU/dt = -(F(i+1/2) - F(i-1/2))/dx, so the fluxes of the program show in
its snapshots. The states jump at random from cell to cell; every kind of wave pattern turns up.
"""
import numpy as np

from harness import GAMMA as G
from harness import MOON, box, conserved, cyc, full, run, side_by_side, steps
from states import B, EN, FLUX, LOOP, M, PS, RO, staircase


def flux(s):
    """The ideal MHD flux along the first direction of s = (ro, u, v, w, bn, y, z, p): (ro, mn, mv, mw, en, y, z)."""
    ro, u, v, w, bn, y, z, p = s
    b2 = bn * bn + y * y + z * z
    en = p / (G - 1) + 0.5 * ro * (u * u + v * v + w * w) + 0.5 * b2
    return np.array([ro * u, ro * u * u + p + 0.5 * b2 - bn * bn, ro * u * v - bn * y, ro * u * w - bn * z,
                     (en + p + 0.5 * b2) * u - bn * (u * bn + v * y + w * z), u * y - bn * v, u * z - bn * w])


def cons(s):
    ro, u, v, w, bn, y, z, p = s
    return np.array([ro, ro * u, ro * v, ro * w, p / (G - 1) + 0.5 * ro * (u * u + v * v + w * w) + 0.5 * (bn * bn + y * y + z * z), y, z])


def speed(ro, b, bn, a2):
    """The larger root of c^4 - (a^2 + b^2/ro) c^2 + a^2 bn^2/ro = 0."""
    s = a2 + (b @ b) / ro
    return np.sqrt(0.5 * (s + np.sqrt(max(s * s - 4 * a2 * bn * bn / ro, 0))))


def riemann(L, R, kind):
    """Numerical flux between two states with the same normal field; None close to the point where HLLD is singular."""
    uL, uR, fL, fR = cons(L), cons(R), flux(L), flux(R)
    cL, cR = (speed(s[0], s[4:7], s[4], G * s[7] / s[0]) for s in (L, R))
    if kind == "LLF":
        c = max(abs(L[1]) + cL, abs(R[1]) + cR)
        return 0.5 * (fL + fR - c * (uR - uL))
    sL, sR = min(L[1], R[1]) - max(cL, cR), max(L[1], R[1]) + max(cL, cR)
    if sL >= 0:
        return fL
    if sR <= 0:
        return fR
    hll = (sR * uR - sL * uL + fL - fR) / (sR - sL)
    if kind == "HLL":
        return (sR * fL - sL * fR + sL * sR * (uR - uL)) / (sR - sL)
    bn, sM = L[4], hll[1] / hll[0]
    ptL, ptR = (s[7] + 0.5 * (s[4:7] @ s[4:7]) for s in (L, R))
    pt = ptL + L[0] * (sL - L[1]) * (sM - L[1])                          # Miyoshi & Kusano 2005, eqs. 38 and 41
    if kind == "LHLLD":                                                  # Minoshima & Miyoshi 2021: less pressure flux at low Mach
        slow = max(speed(s[0], s[4:7], s[4], s[1:4] @ s[1:4]) for s in (L, R))
        th = min(1, slow / max(cL, cR))
        a, b = R[0] * (sR - R[1]), L[0] * (sL - L[1])
        pt = (a * ptL - b * ptR + th * (2 - th) * a * b * (R[1] - L[1])) / (a - b)
    star, inner = [], []
    for s, S, u, t in ((L, sL, uL, ptL), (R, sR, uR, ptR)):
        ro = s[0] * (S - s[1]) / (S - sM)
        if kind == "HLLC":                                               # Gurski 2004: averages for all tangential parts
            v, w, y, z = hll[2] / hll[0], hll[3] / hll[0], hll[5], hll[6]
        else:                                                            # eqs. 44 to 47
            d = s[0] * (S - s[1]) * (S - sM) - bn * bn
            if d < 0.05 * bn * bn:
                return None
            v, w = (s[2 + i] - bn * s[5 + i] * (sM - s[1]) / d for i in (0, 1))
            y, z = (s[5 + i] * (s[0] * (S - s[1]) ** 2 - bn * bn) / d for i in (0, 1))
        vb = s[1:4] @ s[4:7]
        en = ((S - s[1]) * u[4] - t * s[1] + pt * sM + bn * (vb - sM * bn - v * y - w * z)) / (S - sM)
        star.append(np.array([ro, ro * sM, ro * v, ro * w, en, y, z]))
    fsL, fsR = fL + sL * (star[0] - uL), fR + sR * (star[1] - uR)
    if kind == "HLLC":
        return fsL if sM >= 0 else fsR
    rL, rR, sg = np.sqrt(star[0][0]), np.sqrt(star[1][0]), np.sign(bn)
    aL, aR = sM - abs(bn) / rL, sM + abs(bn) / rR                        # eq. 51
    if aL >= 0:
        return fsL
    if aR <= 0:
        return fsR
    (vL, wL), (yL, zL) = star[0][2:4] / rL**2, star[0][5:]
    (vR, wR), (yR, zR) = star[1][2:4] / rR**2, star[1][5:]
    v, w = ((rL * a + rR * b + (d - c) * sg) / (rL + rR) for a, b, c, d in ((vL, vR, yL, yR), (wL, wR, zL, zR)))   # eqs. 59 to 62
    y, z = ((rL * d + rR * c + rL * rR * (b - a) * sg) / (rL + rR) for a, b, c, d in ((vL, vR, yL, yR), (wL, wR, zL, zR)))
    for i, (u, r, side) in enumerate(((star[0], rL, -1), (star[1], rR, 1))):                                    # eq. 63
        en = u[4] + side * r * ((u[2:4] / r**2) @ u[5:] - v * y - w * z) * sg
        inner.append(np.array([u[0], u[1], u[0] * v, u[0] * w, en, y, z]))
    return fsL + aL * (inner[0] - star[0]) if sM >= 0 else fsR + aR * (inner[1] - star[1])


def fluxes():
    """Random jumps: the change in one step is that of the solvers of the papers, with B_n and psi of the GLM method."""
    m = 200

    def case(axis, kind):
        rng = np.random.default_rng(axis)
        grid = box(axis, m, length=1e5)                                  # long, for a step above the smallest allowed
        dx, cfl = 1e5 / m, 1e-8
        r = np.r_[rng.uniform(0.1, 2, (1, m)), rng.uniform(-2, 2, (3, m)) * rng.choice([0.1, 1], m), rng.uniform(-1.5, 1.5, (3, m)),
                  rng.uniform(0.05, 2, (1, m))]                          # ro, u, v, w, bn, y, z, p; in half of the cells slow
        psi = rng.uniform(-0.5, 0.5, m)
        spread = lambda f: np.moveaxis(np.broadcast_to(f, (2, 2, m)), 2, axis - 1)
        v, b = [None] * 3, [None] * 3
        for i, c in enumerate(cyc(axis)):
            v[c], b[c] = spread(r[1 + i]), spread(r[4 + i])
        U = conserved(spread(r[0]), v, b, spread(r[7]), spread(psi))
        s = steps(f"flux-{axis}-{kind}", dict(LOOP, grid=grid, scheme=dict(flux_type=FLUX.index(kind), limiter_type=0),
                                              time=dict(cfl=cfl)), U, 1)
        ch = cfl * dx / s.t
        F, use = np.zeros((9, m)), np.ones(m, bool)                      # through the high face of every cell
        for i in range(m):
            j = (i + 1) % m
            bn = 0.5 * (r[4, i] + r[4, j]) - 0.5 * (psi[j] - psi[i]) / ch            # Dedner et al. 2002, eq. 42
            ps = 0.5 * (psi[i] + psi[j]) - 0.5 * ch * (r[4, j] - r[4, i])
            f = riemann(np.r_[r[:4, i], bn, r[5:, i]], np.r_[r[:4, j], bn, r[5:, j]], kind)
            use[i] = f is not None
            F[:7, i], F[7, i], F[8, i] = f if use[i] else 0, ps, ch * ch * bn
        want = (np.roll(F, 1, 1) - F) / dx
        want[8] -= ch / 0.2 * psi                                        # the damping
        c = cyc(axis)
        order = [RO, *c, EN, 5 + c[1], 5 + c[2], 5 + c[0], PS]
        got = ((full(s) - U) / s.t)[order]
        got = np.moveaxis(got, axis, 1)[:, :, 0, 0]
        ok = use & np.roll(use, 1)
        return (np.abs(got - want)[:, ok].max(1) / np.abs(want[:, ok]).max(1)).max(), ok.mean()

    r = side_by_side(case, [(a, k) for a in (1, 2, 3) for k in FLUX])
    e, share = max(x[0] for x in r), min(x[1] for x in r)
    return e < 1e-4 and share > 0.8, f"{len(r)} x {m} jumps, largest difference {e:.0e} ({1 - share:.0%} left out near the singular point)"


def surface():
    """A uniform oblique wind meets the body: all variables of the cells around it change by the exact fluxes into a vacuum."""
    grid, dx = MOON["grid"], 0.25
    solid = staircase(grid)

    def case(te):
        r = run(f"surface-{te:.0f}", dict(MOON, time=dict(tend=1e9, dtout=1e-12, step_max=1, cfl=1e-5), scheme={},
                                         wind=dict(te_ev=te, ti_ev=te, b_nt=[3.0, 2.0, 3.5])))
        a, b = r(0), r(1)
        got = (full(b) - full(a)) / (b.t - a.t) * dx
        vel, mag, p = np.array([1.0, 0, 0]), full(a)[B, 0, 0, 0], a["pr"][0, 0, 0]
        want = np.zeros_like(got)
        for axis in range(3):
            c = [(axis + i) % 3 for i in range(3)]
            for side in (1, -1):                                         # the solid cell lies on this side
                cs, v = np.sqrt(G * p), side * vel[axis]
                q = 1.0 if v >= cs else max(((G - 1) * v / cs + 2) / (G + 1), 0)     # sound speed of the fan at the face
                w = v if v >= cs else q * cs
                s = np.r_[q ** (2 / (G - 1)), side * w, vel[c[1:]], mag[c], p * q ** (2 * G / (G - 1))]
                if q == 0:
                    s[:2] = 1e-99, 0
                d = side * (flux(s) - flux(np.r_[1.0, vel[c], mag[c], p]))
                at = ~solid & np.roll(solid, -side, axis)
                for i, k in enumerate((RO, *c, EN, 5 + c[1], 5 + c[2])):
                    want[k] -= d[i] * at
        near = ~solid & (np.abs(want).sum(0) > 0)
        return np.abs(got - want)[:8, near].max() / np.abs(want[:8, near]).max(), near.sum()

    r = side_by_side(case, [10.0, 300.0, 3000.0])
    return max(e for e, _ in r) < 1e-3, f"{r[0][1]} cells, largest difference {', '.join(f'{e:.0e}' for e, _ in r)} at Mach 6.9, 1.3 and 0.4"


CASES = [fluxes, surface]
