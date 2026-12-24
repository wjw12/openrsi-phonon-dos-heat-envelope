"""Certified bounds on the electronic entropy from calorimetry; see README.md.

Usage: python3 check.py certificates/standard.json [more files]
Needs python-flint (Arb ball arithmetic). Units: K, mJ/(mol K).
"""
import heapq
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_series, ctx, fmpq

ctx.prec = 192
ctx.cap = 9
ORDER = ctx.cap - 1
MAX_CELLS = 2000000


def num(s):
    q = Fraction(s)
    return arb(fmpq(q.numerator, q.denominator))


def up(x):
    return x.upper()


def low(x):
    return x.lower()


def value(x):
    return x[0] if isinstance(x, arb_series) else x


# Einstein heat capacity and entropy per oscillator, divided by k_B
def heat(x):
    e = (-x).exp()
    return x * x * e / ((1 - e) * (1 - e))


def entropy(x):
    e = (-x).exp()
    return x * e / (1 - e) - (1 - e).log()


# integral of x^4 e^x/(e^x-1)^2 from 0 to z; the terms n > N of the sum are below 1e-100,
# together with their Taylor coefficients in T
def debye_integral(z):
    total = 4 * arb.pi() ** 4 / 15
    for n in range(1, int(300 / float(low(value(z)))) + 3):
        total = total - (-n * z).exp() * (z**4 + 4 * z**3 / n + 12 * z * z / n**2 + 24 * z / n**3 + arb(24) / n**4)
    tail = arb(0, 1e-100)
    return total + (arb_series([tail] * ctx.cap) if isinstance(z, arb_series) else tail)


class Benchmark:
    def __init__(self, path):
        d = json.loads(Path(path).read_text())
        self.d = d
        self.R3 = 3 * num(d["gas_constant"])
        self.T1, self.T2 = (num(t) for t in d["entropy_window"])
        self.fit = [Fraction(t) for t in d["calorimetry_temperatures"]]
        self.interval = [Fraction(t) for t in d["calorimetry_interval"]]
        self.max = num(d["omega_max"])
        self.cut = num(d["anchor_cutoff"])
        t = d["true_state"]
        self.theta, self.wd, self.wo = num(t["debye_temperature"]), num(t["debye_weight"]), num(t["mode_weight"])
        self.mode, self.gamma, self.tc = num(t["mode_frequency"]), num(t["gamma_n"]), num(t["T_c"])
        self.slope = 3 * self.wd / self.theta**3
        self.moments = {
            "-2": 3 * self.wd / self.theta**2 + self.wo / self.mode**2,
            "1": self.wd * self.theta * 3 / 4 + self.wo * self.mode,
            "2": self.wd * self.theta**2 * 3 / 5 + self.wo * self.mode**2,
        }
        self.electronic = self.gamma * (self.tc**3 - self.T1**3) / self.tc**2 + self.gamma * (self.T2 - self.tc)
        self.total = self.electronic + self.debye_entropy(self.T2) - self.debye_entropy(self.T1)
        self.total += self.R3 * self.wo * self.g(self.mode)
        self.target = num(d["target_fraction"]) * self.electronic

    def g(self, w):
        return entropy(w / self.T2) - entropy(w / self.T1)

    def debye_entropy(self, T):
        z = self.theta / T
        return self.R3 * self.wd * (entropy(z) + debye_integral(z) / z**3)

    def cp(self, T):
        z = self.theta / T
        return self.R3 * (3 * self.wd * debye_integral(z) / z**3 + self.wo * heat(self.mode / T)) + self.gamma * T

    # integrals of w^2 heat(w/T) and w^2 entropy(w/T) over [0, cutoff]
    def anchor_heat(self, T):
        return T**3 * debye_integral(self.cut / T)

    def anchor_entropy(self, T):
        z = self.cut / T
        return T**3 * (z**3 * entropy(z) + debye_integral(z)) / 3

    def anchor_moment(self, k):
        return self.cut ** (k + 3) / (k + 3)


def above(u):
    return math.nextafter(float(up(u)), math.inf) if u.is_finite() else math.inf


def supremum(f, first_cell, lo, hi, tol):
    """Upper bound of f on [lo, hi], within tol of sup f. first_cell(h) bounds f on [0, h]."""
    return branch_and_bound(f, first_cell, lo, hi, arb("-inf"), tol)


def nonpositive(f, lo, hi):
    """Whether f <= 0 is proved on [lo, hi]."""
    return branch_and_bound(f, None, lo, hi, arb(0), arb(0), stop=True) <= 0


def branch_and_bound(f, first_cell, lo, hi, best, tol, stop=False):
    start = best
    heap = []

    def add(a, b, best):
        if a == 0:
            u, split = first_cell(b), b / 2
        else:
            m = ((a + b) / 2).mid()
            rho = max(up(b - m), up(m - a))
            c = f(arb_series([m, 1]))
            u = c[0] + abs(f(arb_series([arb(m, rho), 1]))[ORDER]) * rho**ORDER
            for j in range(1, ORDER):
                u += abs(c[j]) * rho**j
            best = max(best, low(c[0]))
            split = (a * b).sqrt().mid() if b > 2 * a else m
        heapq.heappush(heap, (-above(u), next(serial), a, split, b))
        return best

    serial = itertools.count()
    grid = [lo + (hi - lo) * i / 64 for i in range(65)]
    for a, b in zip(grid[:-1], grid[1:]):
        best = add(a, b, best)
    for _ in range(MAX_CELLS):
        if stop and best > start:
            break
        if arb(-heap[0][0]) <= best + tol:
            return arb(-heap[0][0])
        _, _, a, split, b = heapq.heappop(heap)
        best = add(a, split, best)
        best = add(split, b, best)
    return arb("inf")


class Case:
    def __init__(self, b, cert):
        self.b = b
        self.subset = cert["constraints"]
        assert set(self.subset) <= {"anchor", "-2", "1", "2"} and len(set(self.subset)) == len(self.subset)
        self.anchor = "anchor" in self.subset
        self.powers = [k for k in self.subset if k != "anchor"]
        self.eps = num(cert["calorimetry_tolerance"])
        self.continuous = cert["calorimetry"] == "interval"
        assert cert["calorimetry"] in ("interval", "points")
        self.dilation = cert["dilation"]
        assert not (self.dilation and self.continuous)
        tol = b.d["tolerances"]
        self.slope = [b.slope * (1 - num(tol["anchor"])), b.slope * (1 + num(tol["anchor"]))]
        self.moment = {k: [b.moments[k] * (1 - num(tol[k])), b.moments[k] * (1 + num(tol[k]))] for k in self.powers}
        self.start = b.cut if self.anchor else arb(0)

    def allowance(self, T):
        return num(self.b.d["dilation_allowance"][str(T)]) if self.dilation else arb(0)

    def band(self, T):
        c = self.b.cp(num(T))
        return c * (1 - self.eps) - self.allowance(T), c * (1 + self.eps)

    def primal(self, p, side):
        """Value of the electronic entropy for a measure that satisfies all constraints."""
        b = self.b
        A, gamma = Fraction(p["A"]), Fraction(p["gamma"])
        atoms = [(Fraction(w), Fraction(q)) for w, q in p["atoms"]]
        cut = Fraction(b.d["anchor_cutoff"])
        first = cut if self.anchor else 0
        if gamma < 0 or any(q < 0 or w < first or w > Fraction(b.d["omega_max"]) for w, q in atoms):
            return None, "negative weight or frequency outside the support"
        if sum(q for _, q in atoms) + A * cut**3 / 3 != 1:
            return None, "normalization"
        A, gamma = num(A), num(gamma)
        if self.anchor:
            if not (self.slope[0] <= A <= self.slope[1]):
                return None, "Debye slope"
        elif A != 0:
            return None, "Debye part without anchor"
        zero = sum((num(q) for w, q in atoms if w == 0), arb(0))
        rest = [(num(w), num(q)) for w, q in atoms if w > 0]

        def lattice(T):
            c = arb_series([zero]) if isinstance(T, arb_series) else zero
            for w, q in rest:
                c = c + q * heat(w / T)
            if self.anchor:
                c = c + A * b.anchor_heat(T)
            return b.R3 * c

        if self.continuous:
            lo, hi = (num(t) for t in b.interval)
            for s in (1, -1):
                f = lambda T: s * (lattice(T) + gamma * T - b.cp(T)) - self.eps * b.cp(T)
                if not nonpositive(f, lo, hi):
                    return None, "calorimetric band"
        else:
            for T in b.fit:
                l, u = self.band(T)
                if not l <= lattice(num(T)) + gamma * num(T) <= u:
                    return None, f"calorimetric band at {T} K"
        for k in self.powers:
            if k == "-2" and any(w == 0 and q > 0 for w, q in atoms):
                return None, "moment -2"
            m = sum((q * w ** int(k) for w, q in rest), arb(0))
            if self.anchor:
                m += A * b.anchor_moment(int(k))
            if not self.moment[k][0] <= m <= self.moment[k][1]:
                return None, f"moment {k}"
        s = zero * (b.T2 / b.T1).log() + sum((q * b.g(w) for w, q in rest), arb(0))
        if self.anchor:
            s += A * (b.anchor_entropy(b.T2) - b.anchor_entropy(b.T1))
        window = self.allowance("entropy_window") if side == "inf" else arb(0)
        return b.total - b.R3 * s - window, None

    def dual(self, d, side, tol):
        """Bound that holds for every feasible measure: lower bound of inf or upper bound of sup."""
        b = self.b
        s = 1 if side == "inf" else -1
        y = [(Fraction(T), num(v)) for T, v in d["calorimetry"]]
        z = {k: num(v) for k, v in d["moments"].items()}
        if set(z) - set(self.powers):
            return None, "multiplier of a constraint that is not in the subset"
        if self.continuous:
            if any(not b.interval[0] <= T <= b.interval[1] for T, _ in y):
                return None, "temperature outside the interval"
        elif any(T not in b.fit for T, _ in y):
            return None, "temperature not in the list"
        if not self.anchor and "-2" in z and not z["-2"] >= 0:
            return None, "negative multiplier of the inverse-square moment: unbounded at zero frequency"

        def excess(w):
            r = s * b.R3 * b.g(w)
            for T, v in y:
                r = r - v * b.R3 * heat(w / num(T))
            for k, v in z.items():
                r = r - v * w ** int(k) if int(k) > 0 else r - v / (w * w)
            return r

        def first_cell(h):
            u = s * b.R3 * (b.g(h) if s < 0 else (b.T2 / b.T1).log())
            for T, v in y:
                u += max(up(-v * b.R3), up(-v * b.R3 * heat(h / num(T))))
            for k, v in z.items():
                u += max(arb(0), up(-v * h ** int(k))) if int(k) > 0 else -v / (h * h)
            return up(u)

        top = supremum(excess, first_cell, self.start, b.max, tol)
        total = arb(0)
        for T, v in y:
            total += max(up(v * x) for x in self.band(T))
        for k, v in z.items():
            total += max(up(v * x) for x in self.moment[k])
        gamma_max = min(up(self.band(T)[1] / num(T)) for T in b.fit)
        total += max(arb(0), up(-sum((v * num(T) for T, v in y), arb(0)) * gamma_max))
        if self.anchor:
            col = s * b.R3 * (b.anchor_entropy(b.T2) - b.anchor_entropy(b.T1))
            for T, v in y:
                col -= v * b.R3 * b.anchor_heat(num(T))
            for k, v in z.items():
                col -= v * b.anchor_moment(int(k))
            total += max(up(A * col + (1 - A * b.cut**3 / 3) * top) for A in self.slope)
        else:
            total += top
        window = self.allowance("entropy_window") if side == "inf" else arb(0)
        return b.total - s * total - window, None


def check(b, cert, tol=arb("1e-5")):
    """Returns (claim holds, computed intervals {side: [low, high]}, messages)."""
    case = Case(b, cert)
    ok, found, messages = True, {}, []
    for side in ("inf", "sup"):
        part = cert.get(side)
        if part is None:
            continue
        p, why_p = case.primal(part["primal"], side) if "primal" in part else (None, None)
        d, why_d = case.dual(part["dual"], side, tol) if "dual" in part else (None, None)
        messages += [f"{side}: {w}" for w in (why_p, why_d) if w]
        inner, outer = (up(p) if side == "inf" else low(p)) if p is not None else None, None
        if d is not None and d.is_finite():
            outer = low(d) if side == "inf" else up(d)
        found[side] = [outer, inner] if side == "inf" else [inner, outer]
        for bound, claimed, sign in zip(found[side], part["claim"], (1, -1)):
            if claimed is not None and not (bound is not None and sign * bound >= sign * num(claimed)):
                ok = False
                messages.append(f"{side}: claimed bound {claimed} is not certified")
    return ok and not messages, found, messages


def show(x, sign):
    """Four decimals, rounded down (sign 1) or up (sign -1)."""
    return "none" if x is None else f"{sign * math.floor(sign * float(x) * 1e4) / 1e4:.4f}"


def main(paths):
    b = Benchmark(Path(__file__).resolve().parent / "benchmark.json")
    failures = 0
    print(f"electronic entropy of the true state {float(b.electronic):.4f}, target width {float(b.target):.4f} mJ/(mol K)")
    for path in paths:
        for cert in json.loads(Path(path).read_text()):
            ok, found, messages = check(b, cert)
            failures += not ok
            name = "+".join(cert["constraints"]) or "none"
            line = f"{name:16s} {cert['calorimetry']:8s} eps={cert['calorimetry_tolerance']:8s} dilation={'yes' if cert['dilation'] else 'no':3s}"
            for side, (lo, hi) in found.items():
                line += f" {side} in [{show(lo, 1)}, {show(hi, -1)}]"
            if len(found) == 2:
                (o1, i1), (i2, o2) = found["inf"], found["sup"]
                inner = None if i1 is None or i2 is None else low(i2 - i1)
                outer = None if o1 is None or o2 is None else up(o2 - o1)
                line += f" width in [{show(inner, 1)}, {show(outer, -1)}]"
                if outer is not None and outer <= b.target:
                    line += " target reached"
                elif inner is not None and inner > b.target:
                    line += " target not reached"
                else:
                    line += " target undecided"
            print(line, "OK" if ok else "REJECTED " + "; ".join(messages), flush=True)
    return failures


if __name__ == "__main__":
    sys.exit(1 if main(sys.argv[1:]) else 0)
