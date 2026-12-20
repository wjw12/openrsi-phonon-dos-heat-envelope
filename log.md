# Verification Log

- Implemented the Einstein heat-capacity kernel $K_E(\omega/T)$, exact frozen Debye ($300\text{ K}$) + $8\text{ meV}$ Einstein + BCS synthetic benchmark, standard polynomial fit, and pure-NumPy two-phase simplex LP solver in `baseline.py`.
- Verified strong duality ($\le 5.3\times 10^{-8}$) and implemented exact monotonic per-bin discretization bounds leveraging strict monotonicity of $K_E(\omega/T)$ in $\omega$.
- Demonstrated that polynomial subtraction produces an unphysical $\gamma_n = -10.74\text{ mJ/(mol K}^2)$ and $-272.26\text{ mJ/(mol K)}$ entropy bias, while even Tier 2 ($\langle\omega\rangle, \langle\omega^2\rangle$) still leaves a wide envelope unless low-$\omega$ Debye / negative-moment ($\langle\omega^{-2}\rangle$) constraints are incorporated.
