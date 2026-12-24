"""Tests of check.py with correct and incorrect certificates: python3 test_check.py"""
import copy
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb
from scipy.integrate import quad

import check
import solve

HERE = Path(__file__).resolve().parent
B = check.Benchmark(HERE / "benchmark.json")
CERTS = {(tuple(c["constraints"]), c["dilation"]): c for c in json.loads((HERE / "certificates" / "standard.json").read_text())}


def get(*names, dilation=False):
    return copy.deepcopy(CERTS[names, dilation])


def expect(label, cert, accepted):
    ok, found, messages = check.check(B, cert)
    assert ok == accepted, (label, messages)
    print(f"{'accepted' if ok else 'rejected'}  {label}: {'; '.join(messages)}")


def shift(cert, side, i, amount):
    atom = cert[side]["primal"]["atoms"][i]
    atom[1] = str(Fraction(atom[1]) + Fraction(amount))


def numbers():
    for T in solve.FIT:
        assert abs(float(B.cp(arb(T))) - solve.cp(T)) < 1e-7
    lattice = lambda T: (solve.cp(T) - solve.GAMMA * T) / T
    total = quad(lattice, 2, 20, epsabs=1e-9, limit=200)[0] + quad(lambda T: 0.3 * T * T, 2, 10)[0] + 100
    assert abs(float(B.total) - total) < 1e-6 and abs(float(B.electronic) - 199.2) < 1e-12
    for T in solve.FIT:
        assert abs(5e-9 * T * solve.cp(T) ** 2 - float(B.d["dilation_allowance"][f"{T:g}"])) < 1e-6
    print("heat capacities and total entropy agree with numerical quadrature")


def cell():
    """Kernel difference inside one 3 K cell, compared with its midpoint."""
    difference = lambda w: B.R3 * (B.g(arb(1.5)) - B.g(w))
    top = check.supremum(difference, lambda h: check.up(B.R3 * (B.g(arb(1.5)) - B.g(h))), arb(0), arb(3), arb("1e-6"))
    inside = float(difference(arb("2.9")))
    assert inside < float(top) and abs(float(top) - float(difference(arb(3)))) < 1e-5
    print(f"3 K cell: difference at 2.9 K {inside:.4f}, certified maximum over the cell {float(top):.4f}")


def coarse_grid():
    """Multipliers of the linear program on 120 cell midpoints, with the value of that program as claim."""
    from scipy.optimize import linprog

    w = 3.0 * np.arange(120) + 1.5
    c = np.array([solve.cp(T) for T in solve.FIT])
    A = np.array([solve.R3 * solve.heat(w / T) / x for T, x in zip(solve.FIT, c)])
    A = np.hstack([A, (np.array(solve.FIT) / c)[:, None]])
    r = linprog(
        -np.append(solve.R3 * solve.g(w), 0) / 100,
        A_ub=np.vstack([A, -A]),
        b_ub=np.append(np.full(10, 1.005), np.full(10, -0.995)),
        A_eq=[np.append(np.ones(120), 0)],
        b_eq=[1],
        method="highs-ds",
    )
    y = -100 * (r.ineqlin.marginals[:10] - r.ineqlin.marginals[10:]) / c
    grid_value = float(B.total) + 100 * r.fun
    cert = get()
    del cert["sup"]
    cert["inf"] = {"dual": {"calorimetry": [[repr(T), repr(float(v))] for T, v in zip(solve.FIT, y)], "moments": {}}, "claim": [f"{grid_value:.4f}", None]}
    _, found, _ = check.check(B, cert)
    print(f"coarse grid: value {grid_value:.4f}, certified bound from its multipliers {float(found['inf'][0]):.4f}")
    expect("value of the 120-point grid claimed as a bound", cert, False)


def main():
    numbers()
    cell()
    full = ("anchor", "-2", "1", "2")
    for key in ((), ("-2",), full):
        expect(f"certificate {key}", get(*key), True)
        expect(f"certificate {key} with dilation", get(*key, dilation=True), True)

    c = get()
    shift(c, "inf", 0, "1e-9")
    expect("weights sum to 1 + 1e-9", c, False)

    c = get()
    c["inf"]["primal"]["atoms"] += [["50", "-0.001"], ["51", "0.001"]]
    expect("negative weight", c, False)

    c = get()
    c["sup"]["primal"]["gamma"] = "17.5"
    expect("gamma_n outside the calorimetric band", c, False)

    c = get(*full)
    c["sup"]["primal"]["atoms"][0][0] = "29.9"
    expect("atom below the anchor cutoff", c, False)

    c = get(*full)
    c["sup"]["primal"]["A"] = str(Fraction(c["sup"]["primal"]["A"]) * Fraction("1.05"))
    shift(c, "sup", 0, (1 - sum(Fraction(q) for _, q in c["sup"]["primal"]["atoms"])) - Fraction(c["sup"]["primal"]["A"]) * 9000)
    expect("Debye slope outside its tolerance", c, False)

    c = get("-2")
    c["inf"]["primal"] = get()["inf"]["primal"]
    expect("weight at zero frequency with the inverse-square moment", c, False)

    c = get("2")
    c["inf"]["primal"] = get()["inf"]["primal"]
    c["sup"]["primal"] = get()["sup"]["primal"]
    expect("second moment outside its tolerance", c, False)

    c = get("-2")
    c["inf"]["dual"]["moments"]["-2"] = "-" + c["inf"]["dual"]["moments"]["-2"]
    expect("negative multiplier of the inverse-square moment", c, False)

    c = get()
    c["inf"]["dual"]["calorimetry"][0][1] = repr(1.001 * float(c["inf"]["dual"]["calorimetry"][0][1]))
    expect("one multiplier changed by 0.1 per cent", c, False)

    c = get()
    c["inf"]["dual"]["calorimetry"][0][0] = "13"
    expect("multiplier at a temperature that is not in the list", c, False)

    c = get("1")
    c["constraints"] = []
    expect("multiplier of a constraint that is not in the subset", c, False)

    c = get()
    c["inf"]["claim"][0] = str(Fraction(c["inf"]["claim"][0]) + Fraction("0.001"))
    expect("claimed lower bound 0.001 too high", c, False)

    c = get(*full, dilation=True)
    c["dilation"] = False
    expect("dilation allowance used but not declared", c, False)

    c = get()
    c["calorimetry"] = "interval"
    expect("measure for ten temperatures used for the whole interval", c, False)

    coarse_grid()
    print("all tests passed")


if __name__ == "__main__":
    main()
