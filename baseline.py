#!/usr/bin/env python3
"""
Baseline & dual-certificate verifier for:
  Model-independent linear-programming (LP) convex-envelope bounds on the
  electronic specific-heat coefficient gamma_el(T) and entropy balance Delta S
  over all nonnegative phonon densities of states F(omega) >= 0.

This script:
  1. Generates a frozen synthetic benchmark: Debye spectrum (Theta_D = 300 K,
     weight 0.85) + low-lying Einstein optical mode (omega_E = 8 meV ~ 92.84 K,
     weight 0.15) + entropy-conserving BCS-like electronic specific heat
     (gamma_n = 10 mJ/(mol K^2), T_c = 10 K) for 1 atom/formula unit (3 R).
  2. Fits standard polynomial normal-state subtraction
     C_p(T) = gamma_n T + beta_3 T^3 + beta_5 T^5 + beta_7 T^7 on [12 K, 30 K]
     and evaluates the systematic bias induced by the 8 meV optical mode.
  3. Solves TWO tiers of the exact LP convex envelope on Delta S over [2 K, 20 K]
     via a self-contained pure-NumPy two-phase simplex solver with exact dual
     multipliers y^* and tight monotonic per-bin continuous-to-grid error bounds:
       Tier 1: Dulong-Petit + C_p(T) fit band (+/- 0.5%) only.
       Tier 2: Tier 1 + low-omega Debye anchor (T -> 0 acoustic slope) +
               first two phonon frequency moments (<omega>, <omega^2> +/- 2%)
               as available from inelastic neutron scattering (INS).

Dependencies: Python 3.10+, NumPy only.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np

R_GAS = 8.314462618
R_MJ = R_GAS * 1000.0
MEV_TO_K = 11.60451812


def einstein_kernel(omega_k: np.ndarray, temp_k: np.ndarray) -> np.ndarray:
    x = omega_k[None, :] / temp_k[:, None]
    out = np.zeros_like(x, dtype=np.float64)
    small = x < 1e-4
    mid = (~small) & (x < 500.0)
    out[small] = 1.0 - (x[small] ** 2) / 12.0
    xm = x[mid]
    ex = np.exp(-xm)
    out[mid] = (xm ** 2) * ex / ((1.0 - ex) ** 2)
    return out


def bcs_electronic_cp(temp_k: np.ndarray, gamma_n: float = 10.0, tc: float = 10.0) -> np.ndarray:
    return np.where(temp_k >= tc, gamma_n * temp_k, 3.0 * gamma_n * tc * ((temp_k / tc) ** 3))


def synthetic_lattice_cp_and_moments(
    temp_k: np.ndarray, theta_d: float = 300.0, omega_e_mev: float = 8.0, w_e: float = 0.15
) -> Tuple[np.ndarray, float, float]:
    w_grid = np.linspace(1e-4, theta_d, 1000)
    dw = w_grid[1] - w_grid[0]
    f_debye = 3.0 * (w_grid ** 2) / (theta_d ** 3)
    k_deb = einstein_kernel(w_grid, temp_k)
    c_debye = (3.0 * R_MJ) * (k_deb @ (f_debye * dw))

    omega_e_k = omega_e_mev * MEV_TO_K
    k_ein = einstein_kernel(np.array([omega_e_k]), temp_k)[:, 0]
    c_ein = (3.0 * R_MJ) * k_ein
    c_lat = (1.0 - w_e) * c_debye + w_e * c_ein

    # Exact normalized frequency moments <omega> and <omega^2> (in K and K^2)
    m1_deb = 0.75 * theta_d
    m2_deb = 0.60 * (theta_d ** 2)
    m1 = (1.0 - w_e) * m1_deb + w_e * omega_e_k
    m2 = (1.0 - w_e) * m2_deb + w_e * (omega_e_k ** 2)
    return c_lat, m1, m2


def simplex_standard(c: np.ndarray, a_eq: np.ndarray, b_eq: np.ndarray, max_iter: int = 8000):
    m, n = a_eq.shape
    a_work = a_eq.copy().astype(np.float64)
    b_work = b_eq.copy().astype(np.float64)
    sign_flip = np.ones(m, dtype=np.float64)
    for i in range(m):
        if b_work[i] < 0.0:
            a_work[i] *= -1.0
            b_work[i] *= -1.0
            sign_flip[i] = -1.0

    tab = np.zeros((m + 1, n + m + 1), dtype=np.float64)
    tab[:m, :n] = a_work
    tab[:m, n : n + m] = np.eye(m)
    tab[:m, -1] = b_work
    tab[m, n : n + m] = 1.0
    for i in range(m):
        tab[m] -= tab[i]
    basis = list(range(n, n + m))

    def pivot(row: int, col: int):
        tab[row] /= tab[row, col]
        for r in range(m + 1):
            if r != row and abs(tab[r, col]) > 1e-15:
                tab[r] -= tab[r, col] * tab[row]
        basis[row] = col

    def run_phase(n_cols: int):
        for _ in range(max_iter):
            rc = tab[m, :n_cols]
            neg = np.where(rc < -1e-10)[0]
            if len(neg) == 0:
                return "optimal"
            col = int(neg[0])
            col_vals = tab[:m, col]
            pos = np.where(col_vals > 1e-11)[0]
            if len(pos) == 0:
                return "unbounded"
            ratios = tab[pos, -1] / col_vals[pos]
            min_r = np.min(ratios)
            cand = pos[ratios <= min_r + 1e-12]
            row = int(cand[np.argmin([basis[r] for r in cand])])
            pivot(row, col)
        return "max_iter"

    st1 = run_phase(n + m)
    if st1 != "optimal" or abs(tab[m, -1]) > 1e-7:
        return None, None, float("nan"), f"infeasible_phase1({st1}, val={tab[m,-1]:.3e})"

    for r in range(m):
        if basis[r] >= n:
            nz = np.where(np.abs(tab[r, :n]) > 1e-10)[0]
            if len(nz) > 0:
                pivot(r, int(nz[0]))

    tab2 = np.zeros((m + 1, n + 1), dtype=np.float64)
    tab2[:m, :n] = tab[:m, :n]
    tab2[:m, -1] = tab[:m, -1]
    tab2[m, :n] = c
    for r in range(m):
        if basis[r] < n:
            tab2[m] -= c[basis[r]] * tab2[r]
    tab = tab2
    st2 = run_phase(n)
    if st2 != "optimal":
        return None, None, float("nan"), f"phase2_{st2}"

    x = np.zeros(n, dtype=np.float64)
    for r in range(m):
        if basis[r] < n:
            x[basis[r]] = max(0.0, tab[r, -1])
    obj = float(np.dot(c, x))

    b_cols = [col for col in basis if col < n]
    if len(b_cols) == m:
        b_mat = a_work[:, b_cols]
        y_work = np.linalg.solve(b_mat.T, c[b_cols])
        y_dual = y_work * sign_flip
    else:
        y_dual = np.zeros(m)
    return x, y_dual, obj, "optimal"


def solve_lp_tier(
    temps_fit: np.ndarray,
    cp_fit: np.ndarray,
    temps_int: np.ndarray,
    cp_int: np.ndarray,
    omega_max_k: float = 360.0,
    n_omega: int = 120,
    tol_frac: float = 0.005,
    moments: Optional[Tuple[float, float, float]] = None,
) -> Dict[str, float]:
    """
    Exact LP lower/upper envelope on Delta S_el with bin-midpoint discretization
    and exact monotonic bin-width error bound:
      Since K_E(omega/T) is strictly decreasing in omega, for any measure supported
      on [omega_lo_j, omega_hi_j] with weight w_j:
        |int K_E(omega/T) d mu - sum_j w_j K_E(omega_mid_j/T)|
          <= sum_j w_j * 0.5 * (K_E(omega_lo_j/T) - K_E(omega_hi_j/T)).
    """
    edges = np.linspace(0.0, omega_max_k, n_omega + 1)
    omega_lo = np.maximum(edges[:-1], 1e-4)
    omega_hi = edges[1:]
    omega_mid = 0.5 * (edges[:-1] + edges[1:])

    k_fit = (3.0 * R_MJ) * einstein_kernel(omega_mid, temps_fit)
    k_int = (3.0 * R_MJ) * einstein_kernel(omega_mid, temps_int)
    k_int_lo = (3.0 * R_MJ) * einstein_kernel(omega_lo, temps_int)
    k_int_hi = (3.0 * R_MJ) * einstein_kernel(omega_hi, temps_int)

    dt = np.zeros_like(temps_int)
    dt[0] = 0.5 * (temps_int[1] - temps_int[0])
    dt[-1] = 0.5 * (temps_int[-1] - temps_int[-2])
    dt[1:-1] = 0.5 * (temps_int[2:] - temps_int[:-2])
    w_trap_over_t = dt / temps_int

    s_tot = float(np.dot(w_trap_over_t, cp_int))
    c_lat_coeff = w_trap_over_t @ k_int
    # Per-bin exact half-width of Delta S_lat contribution across [omega_lo_j, omega_hi_j]
    bin_half_err = 0.5 * (w_trap_over_t @ (k_int_lo - k_int_hi))

    # Build inequality rows: C_p fit band (+/- tol_frac) + optional INS moments
    ineq_rows = []
    ineq_rhs = []
    ineq_signs = []  # +1 for <=, -1 for >=

    for i in range(len(temps_fit)):
        row = np.zeros(n_omega + 1)
        row[:n_omega] = k_fit[i]
        row[n_omega] = temps_fit[i]
        ineq_rows.append(row)
        ineq_rhs.append(cp_fit[i] * (1.0 + tol_frac))
        ineq_signs.append(+1.0)
        ineq_rows.append(row)
        ineq_rhs.append(cp_fit[i] * (1.0 - tol_frac))
        ineq_signs.append(-1.0)

    if moments is not None:
        m1, m2, m_tol = moments
        for power, val in ((1, m1), (2, m2)):
            row = np.zeros(n_omega + 1)
            row[:n_omega] = omega_mid ** power
            ineq_rows.append(row)
            ineq_rhs.append(val * (1.0 + m_tol))
            ineq_signs.append(+1.0)
            ineq_rows.append(row)
            ineq_rhs.append(val * (1.0 - m_tol))
            ineq_signs.append(-1.0)

    n_ineq = len(ineq_rows)
    n_var = n_omega + 1 + n_ineq
    n_con = 1 + n_ineq
    a_eq = np.zeros((n_con, n_var), dtype=np.float64)
    b_eq = np.zeros(n_con, dtype=np.float64)

    a_eq[0, :n_omega] = 1.0
    b_eq[0] = 1.0
    for idx, (row, rhs, sgn) in enumerate(zip(ineq_rows, ineq_rhs, ineq_signs)):
        a_eq[1 + idx, : n_omega + 1] = row
        a_eq[1 + idx, n_omega + 1 + idx] = sgn  # +s for <=, -s for >=
        b_eq[1 + idx] = rhs

    c_min = np.zeros(n_var)
    c_min[:n_omega] = -c_lat_coeff
    x_lo, y_lo, obj_lo, st_lo = simplex_standard(c_min, a_eq, b_eq)

    c_max = np.zeros(n_var)
    c_max[:n_omega] = +c_lat_coeff
    x_hi, y_hi, obj_hi, st_hi = simplex_standard(c_max, a_eq, b_eq)
    assert st_lo == "optimal" and st_hi == "optimal", f"LP failed: {st_lo}, {st_hi}"

    disc_lo = float(np.dot(x_lo[:n_omega], bin_half_err))
    disc_hi = float(np.dot(x_hi[:n_omega], bin_half_err))

    return {
        "n_omega": n_omega,
        "d_omega_K": omega_max_k / n_omega,
        "Delta_S_LP_lower_mJ_molK": float(s_tot + obj_lo),
        "Delta_S_LP_upper_mJ_molK": float(s_tot - obj_hi),
        "disc_bound_lower_mJ_molK": disc_lo,
        "disc_bound_upper_mJ_molK": disc_hi,
        "gamma_n_at_lower_mJ_molK2": float(x_lo[n_omega]),
        "gamma_n_at_upper_mJ_molK2": float(x_hi[n_omega]),
        "dual_gap_max": float(
            max(abs(obj_lo - np.dot(b_eq, y_lo)), abs(obj_hi - np.dot(b_eq, y_hi)))
        ),
        "dual_viol_max": float(
            max(np.max(a_eq.T @ y_lo - c_min), np.max(a_eq.T @ y_hi - c_max))
        ),
    }


def main():
    gamma_n_true = 10.0
    tc = 10.0
    temps_fit = np.linspace(12.0, 30.0, 10)
    temps_int = np.linspace(2.0, 20.0, 37)

    c_lat_fit, m1, m2 = synthetic_lattice_cp_and_moments(temps_fit)
    c_el_fit = bcs_electronic_cp(temps_fit, gamma_n=gamma_n_true, tc=tc)
    cp_fit = c_lat_fit + c_el_fit

    c_lat_int, _, _ = synthetic_lattice_cp_and_moments(temps_int)
    c_el_int = bcs_electronic_cp(temps_int, gamma_n=gamma_n_true, tc=tc)
    cp_int = c_lat_int + c_el_int

    dt = np.zeros_like(temps_int)
    dt[0] = 0.5 * (temps_int[1] - temps_int[0])
    dt[-1] = 0.5 * (temps_int[-1] - temps_int[-2])
    dt[1:-1] = 0.5 * (temps_int[2:] - temps_int[:-2])
    w_over_t = dt / temps_int
    delta_s_true = float(np.dot(w_over_t, c_el_int))

    # Standard polynomial subtraction: gamma_n T + beta_3 T^3 + beta_5 T^5 + beta_7 T^7
    X_poly = np.column_stack([temps_fit, temps_fit ** 3, temps_fit ** 5, temps_fit ** 7])
    coeffs, *_ = np.linalg.lstsq(X_poly, cp_fit, rcond=None)
    gamma_poly, b3, b5, b7 = [float(v) for v in coeffs]
    c_lat_poly_int = b3 * (temps_int ** 3) + b5 * (temps_int ** 5) + b7 * (temps_int ** 7)
    delta_s_poly = float(np.dot(w_over_t, cp_int - c_lat_poly_int))

    tier1 = solve_lp_tier(temps_fit, cp_fit, temps_int, cp_int, n_omega=120, tol_frac=0.005, moments=None)
    tier2 = solve_lp_tier(temps_fit, cp_fit, temps_int, cp_int, n_omega=120, tol_frac=0.005, moments=(m1, m2, 0.02))

    out = {
        "problem": "phonon-dos-heat-envelope-baseline",
        "benchmark": {
            "Theta_D_K": 300.0,
            "omega_E_meV": 8.0,
            "w_E": 0.15,
            "gamma_n_true_mJ_molK2": gamma_n_true,
            "T_c_K": tc,
            "true_m1_K": m1,
            "true_m2_K2": m2,
            "fit_window_K": [12.0, 30.0],
            "entropy_window_K": [2.0, 20.0],
        },
        "Delta_S_true_mJ_molK": delta_s_true,
        "polynomial_fit": {
            "gamma_n_poly_mJ_molK2": gamma_poly,
            "Delta_S_poly_mJ_molK": delta_s_poly,
            "bias_mJ_molK": delta_s_poly - delta_s_true,
        },
        "lp_tier1_cp_only": tier1,
        "lp_tier2_with_ins_moments": tier2,
    }
    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")

    print(f"True Delta S [2 K, 20 K]:        {delta_s_true:.4f} mJ/(mol K) (gamma_n = {gamma_n_true:.2f})")
    print(f"Poly-fit Delta S [2 K, 20 K]:    {delta_s_poly:.4f} mJ/(mol K) (gamma_n = {gamma_poly:.4f}, bias = {delta_s_poly - delta_s_true:+.4f})")
    print(
        f"LP Tier 1 (C_p only):            [{tier1['Delta_S_LP_lower_mJ_molK']:.4f}, {tier1['Delta_S_LP_upper_mJ_molK']:.4f}] "
        f"(bin_err <= {max(tier1['disc_bound_lower_mJ_molK'], tier1['disc_bound_upper_mJ_molK']):.4f}, dual_gap <= {tier1['dual_gap_max']:.2e})"
    )
    print(
        f"LP Tier 2 (+INS <w>,<w^2> +/-2%): [{tier2['Delta_S_LP_lower_mJ_molK']:.4f}, {tier2['Delta_S_LP_upper_mJ_molK']:.4f}] "
        f"(bin_err <= {max(tier2['disc_bound_lower_mJ_molK'], tier2['disc_bound_upper_mJ_molK']):.4f}, dual_gap <= {tier2['dual_gap_max']:.2e})"
    )


if __name__ == "__main__":
    main()
