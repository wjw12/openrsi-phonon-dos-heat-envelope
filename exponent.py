"""Exponent of the power-law upper bound on the width W(eps) derived in README.md.

The plane cut along +-i[q, infinity), q = 2 pi / omega_max, is mapped to the unit disc; E = [1/30 K, 1/12 K]
and -E become two real slits, and their harmonic measures follow from a Chebyshev expansion of the charge.
"""
import json
from pathlib import Path

import numpy as np

D = json.loads((Path(__file__).resolve().parent / "benchmark.json").read_text())
Q = 2 * np.pi / float(D["omega_max"])
TA, TB = map(float, D["calorimetry_interval"])
T1 = float(D["entropy_window"][0])


def disc(beta):
    return (np.sqrt(beta**2 + Q**2) - Q) / beta


def harmonic_measures(points, m=40, n=400):
    """Harmonic measures of E and -E in the disc without the slits, at real points in [0, 1) outside E."""
    a, b = disc(1 / TB), disc(1 / TA)
    c, r = (a + b) / 2, (b - a) / 2
    k = np.arange(m)
    angle = np.pi * (np.arange(n) + 0.5) / n
    t, T = c + r * np.cos(angle), np.cos(np.outer(angle, k)) / n
    u = np.pi * (np.arange(2 * m) + 0.5) / (2 * m)
    x = c + r * np.cos(u)
    own = np.column_stack([np.full(2 * m, -np.log(r / 2))] + [np.cos(j * u) / j for j in k[1:]])
    own = own + np.log(1 - np.outer(x, t)) @ T
    image = lambda x: np.log((1 + np.outer(x, t)) / (x[:, None] + t)) @ T
    even = np.linalg.lstsq(own + image(x), np.ones(2 * m), rcond=None)[0]
    odd = np.linalg.lstsq(own - image(x), np.ones(2 * m), rcond=None)[0]
    p = np.atleast_1d(points)
    direct = np.log((1 - np.outer(p, t)) / abs(p[:, None] - t)) @ T
    s, d = (direct + image(p)) @ even, (direct - image(p)) @ odd
    return (s + d) / 2, (s - d) / 2


h = harmonic_measures(0.0)[0][0]
a = h / (1 - h)
print(f"h = {h:.4f}, a = h/(1-h) = {a:.4f}")
for T in (T1, 4.0, 6.0, 8.0, 10.0):
    plus, minus = harmonic_measures(disc(1 / T))
    print(f"T = {T:4.1f} K: exponent of the lattice heat capacity difference {plus[0] + a * minus[0]:.4f}")
