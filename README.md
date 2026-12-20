# Model-Independent LP Convex-Envelope Bounds on Electronic Specific Heat and Entropy Balance

Reference synthetic benchmark, pure-NumPy two-phase simplex LP solver, and dual-certificate verifier for bounding the electronic specific-heat coefficient $\gamma_{\mathrm{el}}(T) = [C_p(T) - C_{\mathrm{lat}}(T)]/T$ and entropy change $\Delta S = \int_{T_1}^{T_2} \gamma_{\mathrm{el}}(T)\,dT$ over all nonnegative phonon densities of states $F(\omega) \ge 0$.

## Quick start

```bash
python3 baseline.py
```

`baseline.py` requires only Python 3.10+ and NumPy. It generates a frozen synthetic benchmark (Debye $\Theta_D = 300\text{ K}$ with weight $0.85$ + low-lying $8\text{ meV}$ Einstein optical mode with weight $0.15$ + entropy-conserving BCS electronic specific heat with $\gamma_n = 10\text{ mJ/(mol K}^2), T_c = 10\text{ K}$), compares standard polynomial subtraction against two LP convex-envelope tiers, verifies strong duality ($\le 5.3\times 10^{-8}$), and writes `results.json`.

## Verified synthetic benchmark (`results.json`, $[T_1, T_2] = [2\text{ K}, 20\text{ K}]$)

| Method | $\gamma_n$ (mJ/mol K$^2$) | $\Delta S$ (mJ/mol K) | Notes |
| :--- | :---: | :---: | :--- |
| **Ground truth** | $10.0000$ | $194.3000$ | Debye ($300\text{ K}$) + $8\text{ meV}$ optical mode |
| **Polynomial fit** ($\gamma T + \beta_3 T^3 + \beta_5 T^5 + \beta_7 T^7$) | $-10.7395$ | $-77.9586$ | Systematic bias $-272.26$ mJ/(mol K) |
| **LP Tier 1** (Dulong-Petit + $C_p$ band $\pm 0.5\%$) | $[0.0, 16.5]$ | $[-145.8567, +279.9318]$ | Dual gap $\le 3.74\times 10^{-8}$, bin err $\le 28.58$ |
| **LP Tier 2** (Tier 1 + INS $\langle\omega\rangle, \langle\omega^2\rangle \pm 2\%$) | $[0.0, 16.5]$ | $[-144.8741, +279.7709]$ | Dual gap $\le 5.27\times 10^{-8}$, bin err $\le 28.58$ |

## Files

- `baseline.py`: Frozen synthetic benchmark, polynomial fit, pure-NumPy two-phase simplex LP solver, and exact monotonic per-bin discretization error bound.
- `results.json`: Exact output produced by `python3 baseline.py`.
- `log.md`: Problem refinement and verification log.
