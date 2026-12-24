"""Floating-point solver that writes certificates for check.py.

Usage: python3 solve.py standard                     ten temperatures, all subsets
       python3 solve.py interval                     band on the whole interval, cases in RUNS
       python3 solve.py interval EPS [constraint...] one such case
Exchange method: linear program on a frequency grid, refined where the dual inequality fails.
"""
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "benchmark.json").read_text())
R3 = 3 * float(D["gas_constant"])
T1, T2 = map(float, D["entropy_window"])
WMAX, CUT = float(D["omega_max"]), float(D["anchor_cutoff"])
S = {k: float(v) for k, v in D["true_state"].items()}
THETA, WD, WO, MODE, GAMMA = S["debye_temperature"], S["debye_weight"], S["mode_weight"], S["mode_frequency"], S["gamma_n"]
FIT = [float(t) for t in D["calorimetry_temperatures"]]
SLOPE = 3 * WD / THETA**3
MOMENT = {"-2": 3 * WD / THETA**2 + WO / MODE**2, "1": WD * THETA * 0.75 + WO * MODE, "2": WD * THETA**2 * 0.6 + WO * MODE**2}
SCALE = 100.0
WTINY = 1e-4


def heat(x):
    x = np.asarray(x, float)
    y = np.clip(x / 2, 1e-6, 300)
    return np.where(x < 1e-5, 1 - x * x / 12, (y / np.sinh(y)) ** 2)


def g(w):
    x1, x2 = np.maximum(w, 1e-9) / T1, np.maximum(w, 1e-9) / T2
    s = lambda x: x / np.expm1(x) - np.log(-np.expm1(-x))
    return s(x2) - s(x1)


def integral(f, a, b):
    return quad(lambda w: w * w * float(f(w)), a, b, epsabs=1e-14, epsrel=1e-13, limit=400)[0]


def cp(T):
    return R3 * (SLOPE * integral(lambda w: heat(w / T), 0, THETA) + WO * float(heat(MODE / T))) + GAMMA * T


def solve(subset, side, eps, temps, dilation, shrink=1e-9):
    for size in (300, 260, 340, 420, 500, 700):
        try:
            return exchange(subset, side, eps, temps, dilation, shrink, size)
        except RuntimeError as failure:
            message = failure
    raise RuntimeError(message)


def exchange(subset, side, eps, temps, dilation, shrink, size):
    anchor = "anchor" in subset
    singular = "-2" in subset and not anchor
    lo = CUT if anchor else (WTINY if singular else 0.0)
    sign = 1 if side == "sup" else -1  # sup of the electronic entropy = minimum of the lattice entropy
    weight = (lambda w: 1 + (10 / np.maximum(w, 1e-9)) ** 2) if singular else np.ones_like
    rows, gam, low, high, scale = [np.ones_like], [0.0], [1.0], [1.0], [1.0]
    for T in temps:
        c = cp(T) * eps
        slack = float(D["dilation_allowance"][f"{T:g}"]) if dilation else 0.0
        rows.append(lambda w, T=T, c=c: R3 * heat(w / T) / c)
        gam.append(T / c)
        low.append(1 / eps - (1 - shrink) - slack * (1 - shrink) / c)
        high.append(1 / eps + (1 - shrink))
        scale.append(c)
    powers = [k for k in subset if k != "anchor"]
    for k in powers:
        t = float(D["tolerances"][k]) * (1 - shrink)
        rows.append(lambda w, k=k: np.maximum(w, 1e-9) ** float(k) / MOMENT[k])
        gam.append(0.0)
        low.append(-np.inf if k == "-2" and singular else 1 - t)
        high.append(1 + t)
        scale.append(MOMENT[k])
    column = lambda w: np.array([r(w) for r in rows]) / weight(w)
    cost = lambda w: sign * R3 * g(w) / SCALE / weight(w)
    acol = np.array([SLOPE * integral(r, 0, CUT) for r in rows]) if anchor else np.zeros(len(rows))
    acost = sign * SLOPE * integral(g, 0, CUT) * R3 / SCALE if anchor else 0.0
    ta = float(D["tolerances"]["anchor"]) * (1 - shrink)
    abound = (1 - ta, 1 + ta) if anchor else (0, 0)

    grid = lambda n: np.unique(np.concatenate([[lo], np.geomspace(max(lo, 1e-3), WMAX, n), np.linspace(lo, WMAX, n)]))
    w, fine = grid(size), grid(8000)
    Ff, cf = column(fine), cost(fine)
    iu = [i for i in range(1, len(rows)) if np.isfinite(high[i])]
    il = [i for i in range(1, len(rows)) if np.isfinite(low[i])]
    for _ in range(40):
        A = np.column_stack([column(w), gam, acol])
        for tolerance, presolve in itertools.product((1e-10, 1e-9, 1e-8, 1e-7), (True, False)):
            r = linprog(
                np.concatenate([cost(w), [0.0, acost]]),
                A_ub=np.vstack([A[iu], -A[il]]),
                b_ub=np.concatenate([[high[i] for i in iu], [-low[i] for i in il]]),
                A_eq=A[:1],
                b_eq=[1.0],
                bounds=[(0, None)] * (len(w) + 1) + [abound],
                method="highs-ds",
                options=dict(presolve=presolve, primal_feasibility_tolerance=tolerance, dual_feasibility_tolerance=tolerance),
            )
            if r.status == 0:
                break
        else:
            raise RuntimeError(r.message)
        y = np.zeros(len(rows))
        y[0] = r.eqlin.marginals[0]
        y[iu] += r.ineqlin.marginals[: len(iu)]
        y[il] -= r.ineqlin.marginals[len(iu) :]
        red = cf - y @ Ff
        pad = np.concatenate([[np.inf], red, [np.inf]])
        bad = np.where((red <= pad[:-2]) & (red <= pad[2:]) & (red < -1e-9))[0]
        if len(bad) == 0:
            break
        local = [np.linspace(fine[max(i - 1, 0)], fine[min(i + 1, len(fine) - 1)], 9) for i in bad]
        w = np.unique(np.concatenate([w, *local]))
    x = r.x[: len(w)] / weight(w)
    return exact(w, x, r.x[-2], SLOPE * r.x[-1] if anchor else 0.0, singular), multipliers(y, scale, temps, powers, singular)


def exact(w, x, gamma, slope, singular):
    """Decimal measure with exact normalization."""
    atoms = [[repr(float(a)), Fraction(f"{q:.20f}")] for a, q in zip(w, x) if q > 1e-15]
    if singular:
        missing = MOMENT["-2"] * (1 - 0.99 * float(D["tolerances"]["-2"])) - sum(float(q) / float(a) ** 2 for a, q in atoms)
        if missing > 0:
            atoms.append([repr(WTINY), Fraction(f"{missing * WTINY**2:.20f}")])
    slope = Fraction(f"{slope:.25f}")
    big = max(atoms, key=lambda t: t[1])
    big[1] += 1 - sum(q for _, q in atoms) - slope * Fraction(D["anchor_cutoff"]) ** 3 / 3
    text = lambda q: f"{q.numerator}/{q.denominator}" if (q * 10**30).denominator != 1 else decimal(q)
    return {"A": text(slope), "gamma": repr(float(max(gamma, 0.0))), "atoms": [[a, text(q)] for a, q in atoms]}


def decimal(q):
    s = f"{int(q * 10**30):031d}"
    return (s[:-30] + "." + s[-30:]).rstrip("0").rstrip(".")


def multipliers(y, scale, temps, powers, singular):
    """Multipliers in the units and sign convention of check.py."""
    v = [float(-a * SCALE / c) for a, c in zip(y, scale)]
    n = 1 + len(temps)
    return {
        "calorimetry": [[repr(float(T)), repr(a)] for T, a in zip(temps, v[1:n]) if a != 0],
        "moments": {k: repr(max(a, 0.0) if k == "-2" and singular else a) for k, a in zip(powers, v[n:]) if a != 0},
    }


def subsets():
    names = D["constraints"]
    return [list(c) for r in range(len(names) + 1) for c in itertools.combinations(names, r)]


def certificate(subset, eps, calorimetry, dilation, shrink=1e-3):
    cert = {"constraints": subset, "calorimetry": calorimetry, "calorimetry_tolerance": eps, "dilation": dilation}
    for side in ("inf", "sup"):
        if calorimetry == "points":
            primal, dual = solve(subset, side, float(eps), FIT, dilation)
        else:
            primal, dual = solve_interval(subset, side, float(eps), shrink)
        cert[side] = {"primal": primal, "dual": dual, "claim": [None, None]}
    return cert


def solve_interval(subset, side, eps, shrink):
    """Add temperatures where the band is exceeded until the excess is below the shrinking of the band."""
    a, b = map(float, D["calorimetry_interval"])
    temps = [float(round(x, 6)) for x in (a + b) / 2 - (b - a) / 2 * np.cos(np.pi * np.arange(16) / 15)]
    fine = np.linspace(a, b, 1801)
    true = np.array([cp(T) for T in fine])
    for _ in range(20):
        primal, dual = solve(subset, side, eps, temps, False, shrink)
        c = float(primal["gamma"]) * fine
        for w, q in primal["atoms"]:
            c = c + R3 * float(Fraction(q)) * heat(float(w) / fine)
        if "anchor" in subset:
            c = c + R3 * float(Fraction(primal["A"])) * np.array([integral(lambda w: heat(w / T), 0, CUT) for T in fine])
        excess = np.concatenate([[0], abs(c / true - 1) / eps - (1 - shrink / 2), [0]])
        bad = np.where((excess[1:-1] > 0) & (excess[1:-1] >= excess[:-2]) & (excess[1:-1] >= excess[2:]))[0]
        print(subset, side, eps, len(temps), "largest excess", excess.max(), file=sys.stderr, flush=True)
        if len(bad) == 0:
            break
        temps = sorted(set(temps) | {float(round(fine[i], 6)) for i in bad})
    return primal, dual


def claims(certs):
    """Fill in the claims with the values certified by check.py, rounded outward to 1e-4."""
    import check

    b = check.Benchmark(HERE / "benchmark.json")
    for c in certs:
        _, found, messages = check.check(b, c)
        print(c["constraints"], {k: [str(check.show(v[0], 1)), str(check.show(v[1], -1))] for k, v in found.items()}, messages, flush=True)
        for side, v in found.items():
            c[side]["claim"] = [None if x is None else check.show(x, s) for x, s in zip(v, (1, -1))]


RUNS = [
    ([], "5e-3", 1e-3),
    ([], "1e-4", 1e-3),
    ([], "1e-6", 1e-3),
    ([], "1e-8", 1e-3),
    ([], "1e-9", 1e-3),
    ([], "1.8e-10", 1e-3),
    (["1", "2"], "2e-10", 1e-3),
    (["-2", "1", "2"], "3e-10", 1e-2),
    (["anchor"], "4e-9", 1e-3),
    (["anchor", "1", "2"], "5e-9", 1e-3),
    (["anchor", "-2", "1", "2"], "8e-9", 1e-3),
]

if __name__ == "__main__":
    if sys.argv[1] == "standard":
        certs = [certificate(s, D["calorimetry_tolerance"], "points", dil) for dil in (False, True) for s in subsets()]
    elif len(sys.argv) == 2:
        certs = [certificate(s, eps, "interval", False, shrink) for s, eps, shrink in RUNS]
    else:
        certs = [certificate(sys.argv[3:], sys.argv[2], "interval", False)]
    claims(certs)
    (HERE / "certificates").mkdir(exist_ok=True)
    (HERE / "certificates" / ("_".join(sys.argv[1:]) + ".json")).write_text(json.dumps(certs, indent=1) + "\n")
