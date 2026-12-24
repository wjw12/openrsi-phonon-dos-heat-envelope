"""Polynomial subtraction on the benchmark: least squares for gamma T + b3 T^3 + b5 T^5 + b7 T^7."""
import numpy as np

import solve

T = np.array(solve.FIT)
total = solve.R3 * (
    solve.SLOPE * solve.integral(solve.g, 0, solve.THETA) + solve.WO * float(solve.g(solve.MODE))
) + 199.2
b = np.linalg.lstsq(np.column_stack([T, T**3, T**5, T**7]), np.array([solve.cp(t) for t in T]), rcond=None)[0]
lattice = sum(c * (solve.T2**n - solve.T1**n) / n for c, n in zip(b[1:], (3, 5, 7)))
print(f"gamma_n = {b[0]:.3f} mJ/(mol K^2), electronic entropy = {total - lattice:.2f} mJ/(mol K)")
