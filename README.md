# Certified bounds on the electronic entropy from calorimetry, over all nonnegative phonon densities of states

The program `check.py` verifies lower and upper bounds on the electronic entropy between 2 and 20 K that hold for every nonnegative phonon density of states compatible with a set of data. The verification uses ball arithmetic (Arb) and treats frequency as a continuous variable, including the limit of zero frequency. All inputs are in `benchmark.json`.

## Definitions

Frequencies are in kelvin (hbar omega / k_B); heat capacities and entropies are in mJ/(mol K), for one atom per formula unit. R = 8314.46261815324 mJ/(mol K).

- K(x) = x² eˣ/(eˣ − 1)², K(0) = 1, and s(x) = x/(eˣ − 1) − ln(1 − e⁻ˣ), so that s′(x) = −K(x)/x.
- A state is a pair (μ, γ_n): a nonnegative measure μ on [0, 360 K] with total mass 1 and a number γ_n ≥ 0. Its lattice heat capacity is C_lat(T) = 3R ∫ K(ω/T) dμ(ω).
- The true state is μ* = 0.85 × (Debye density 3ω²/Θ³, Θ = 300 K) + 0.15 × (unit mass at 92.83614496 K, that is 8 meV), γ_n* = 10 mJ/(mol K²), with T_c = 10 K. The heat capacity C_p(T) is C_lat of μ* plus C_el(T) = γ_n* T for T ≥ 10 K and 3 γ_n* T_c (T/T_c)³ below. It is taken as exactly known in the entropy window.
- The electronic entropy of a state is the continuous integral ΔS = ∫ from 2 to 20 K of [C_p(T) − C_lat(T) − C_dil(T)]/T dT = S_tot − 3R ∫ [s(ω/20) − s(ω/2)] dμ(ω) − S_dil, with S_tot = 567.4918 (the program uses the exact expression). For the true state ΔS = 99.2 + 100 = 199.2.

Constraints:

- Calorimetry (always present): |C_lat(T) + γ_n T − C_p(T)| ≤ ε C_p(T). Form `points`: T = 12, 14, ..., 30 K. Form `interval`: every T in [12, 30] K. The standard value is ε = 0.005.
- `anchor`: on [0, 30 K) the measure is A ω² dω with one constant A within 2 per cent of 3 × 0.85/300³ K⁻³.
- `-2`, `1`, `2`: ∫ ωᵏ dμ within 2 per cent of its value for μ*, for k = −2, 1, 2. For k = −2 no mass is allowed at ω = 0.
- Dilation allowance (yes or no, form `points` only): C_lat(T) + γ_n T + C_dil(T) replaces C_lat(T) + γ_n T, where 0 ≤ C_dil(T_i) ≤ δ_i at the ten temperatures and 0 ≤ S_dil ≤ 0.034 in the entropy window. The numbers δ_i are 5×10⁻⁹ T C_p(T)² in these units, rounded to 10⁻⁶; 0.034 is the integral of 5×10⁻⁹ C_p(T)² over the window (0.0338), rounded up. Without the allowance C_dil = 0.

The nonnegativity of C_el(T) in the window is not imposed, so that lower bounds can be negative.

For a subset s of {anchor, −2, 1, 2}, W_s is the difference between the supremum and the infimum of ΔS. The target is W_s ≤ 19.92, 10 per cent of 199.2. A subset is minimal if it meets the target and none of its proper subsets does. W_s does not increase when constraints are added and does not decrease when ε is increased.

## What the checking program verifies

Measure (inner bound). Atoms (ω_j, w_j), A and γ_n are read as exact rational numbers. The program checks the sign and support conditions, the normalization exactly, and every constraint in ball arithmetic. In the form `interval` the band is proved for all T by subdivision of [12, 30] K.

Multipliers (outer bound). For numbers y_i at temperatures T_i and z_k for the moments, define r(ω) = 3R[s(ω/20) − s(ω/2)] − Σ y_i 3R K(ω/T_i) − Σ z_k ωᵏ. For every admissible state, the lattice entropy is at most the largest value allowed by the constraints of Σ y_i C_lat(T_i) + Σ z_k ∫ ωᵏ dμ, plus sup r. The program computes a rigorous upper bound of sup r on the whole of [0, 360 K] (or [30, 360 K] with the anchor, where the Debye part is integrated in closed form). Any multipliers therefore give a correct bound, and no error of a frequency grid enters. The same holds for −ΔS with the signs reversed.

- Subdivision uses Taylor polynomials with an enclosed remainder. In the cell [0, h] it uses that K and s(ω/20) − s(ω/2) decrease with ω, with the limits 1 and ln 10 at ω = 0.
- For k = −2 without the anchor, r contains −z ω⁻². If z < 0, sup r is infinite and the certificate is rejected. If z ≥ 0, this term is at most −z h⁻² on [0, h]. The lower limit of this moment has no influence on W_s: a mass of order ω² placed at small ω raises the moment to any value and changes everything else by an arbitrarily small amount.

## Results

`certificates/standard.json` contains the 16 subsets at ε = 0.005 at ten temperatures, without and with dilation allowance. Each infimum and supremum is enclosed to 3×10⁻⁴. No subset reaches the target. Values without the allowance (`results.txt` has all of them):

| subset | inf ΔS | sup ΔS | W |
| :--- | ---: | ---: | ---: |
| none | −143.38 | 284.97 | 428.34 |
| 1 | −142.34 | 284.94 | 427.29 |
| 2 | −142.42 | 284.81 | 427.23 |
| 1, 2 | −142.34 | 284.81 | 427.15 |
| anchor | 46.46 | 261.84 | 215.39 |
| anchor, 1 | 46.64 | 261.79 | 215.15 |
| anchor, 2 | 46.64 | 261.66 | 215.02 |
| anchor, 1, 2 | 46.64 | 261.66 | 215.02 |
| −2 | 98.16 | 284.97 | 186.81 |
| −2, 1 | 130.23 | 284.94 | 154.71 |
| −2, 2 | 133.83 | 284.81 | 150.98 |
| −2, 1, 2 | 133.83 | 284.81 | 150.98 |
| anchor, −2 | 125.07 | 240.97 | 115.90 |
| anchor, −2, 1 | 163.16 | 234.35 | 71.19 |
| anchor, −2, 2 | 166.02 | 233.38 | 67.36 |
| anchor, −2, 1, 2 | 166.02 | 233.38 | 67.36 |

`certificates/interval.json` contains cases with the band on the whole interval [12, 30] K and smaller ε. Width for the empty subset: 426.6 at ε = 5×10⁻³, 328.3 at 10⁻⁴, 257.7 at 10⁻⁶, 69.3 at 10⁻⁸, 42.0 at 10⁻⁹, 19.5 at 1.8×10⁻¹⁰.

Because W_s is monotonic in ε and in s, six of the certificates locate for all 16 subsets the largest ε for which the target is reached:

| subsets | target reached at | target not reached at |
| :--- | ---: | ---: |
| none; 1; 2; 1, 2 | 1.8×10⁻¹⁰ | 2×10⁻¹⁰ |
| −2; −2, 1; −2, 2; −2, 1, 2 | 1.8×10⁻¹⁰ | 3×10⁻¹⁰ |
| anchor; anchor, 1; anchor, 2; anchor, 1, 2 | 4×10⁻⁹ | 5×10⁻⁹ |
| anchor, −2; anchor, −2, 1; anchor, −2, 2; anchor, −2, 1, 2 | 4×10⁻⁹ | 8×10⁻⁹ |

Hence, with the tolerances of the other constraints fixed at 2 per cent, the target requires a relative calorimetric accuracy of order 10⁻⁹ or better on the whole interval. The floating-point solver becomes unreliable below about 2×10⁻¹⁰.

For comparison, a least-squares fit of γ_n T + β₃T³ + β₅T⁵ + β₇T⁷ to C_p at the ten temperatures gives γ_n = −10.74 mJ/(mol K²) and ΔS = −73.08 mJ/(mol K) (`polynomial_fit.py`).

## Upper bound on the width for small ε

Let W(ε) be the width for the empty subset with the band on [T_a, T_b] = [12, 30] K, T_1 = 2 K, Ω = 360 K, q = 2π/Ω, and D the complex plane without the two half-lines ±i[q, ∞).

Statement: lim inf of ln W(ε)/ln ε for ε → 0 is at least 0.1028 (numerical value of an explicit harmonic-measure expression). Since W is a concave function of ε, lim sup is at most 1.

Proof. Take two admissible states with difference ν of the measures and δ of the γ_n. With β = 1/T let H(β) = 3R ∫ K(βω) dν(ω) and f(β) = β H(β) + δ.

1. K(z) = (z/2)²/sinh²(z/2) is even with poles at 2πin, n ≠ 0. Hence H is even and analytic in D, and f(β) + f(−β) = 2δ. For η > 0 remove from D the points with |β| ≥ q − η and |Re β| ≤ η|β|, and call the rest D_η. There |K(βω)| is bounded by a constant c(η), because |K(z)| ≤ |z|²/(Re z)² follows from |sinh(x + iy)|² ≥ x², and because |βω| stays below 2π for |β| < q − η. So |f(β)| ≤ c(η)(1 + |β|) on D_η.
2. On E = [1/T_b, 1/T_a] the two bands give |f| ≤ c ε. On −E, |f| ≤ 2|δ| + c ε. The number |δ| is bounded.
3. Let u₊ and u₋ be the harmonic measures of E and −E in D_η without E and −E. The function ln|f| is subharmonic, and its logarithmic growth at infinity is compensated by the harmonic function ln|β − 2iq|. Hence |f(β)| ≤ c(η)(1 + |β|) ε^{u₊(β)} max(|δ|, ε)^{u₋(β)}.
4. At β = 0, f = δ and u₊ = u₋ = h, so |δ| ≤ c ε^a with a = h/(1 − h). Then |f(β)| ≤ c ε^{u₊(β) + a u₋(β)} for β in [1/T_a, 1/T_1].
5. The difference of the two values of ΔS is −∫ H(1/T) dT/T over [2, 20] K with H = (f − δ)/β. Its size is at most c ε^θ with θ the smaller of a and the minimum of u₊ + a u₋ on [1/T_a, 1/T_1]. For η → 0 the harmonic measures converge to those of D.

`exponent.py` evaluates h = 0.1466, a = 0.1718 and u₊ + a u₋ = 0.1028 at T = 2 K, 0.2091 at 4 K, 0.3232 at 6 K, 0.4528 at 8 K, 0.6161 at 10 K. The values of h, a and those at 2 and 6 K agree within 5×10⁻⁴ with a random-walk calculation with 10⁶ walks (not included); they are not computed in interval arithmetic.

No matching lower bound on W(ε) is proved here.

## Format of a certificate

A file is a list of cases. Each case has `constraints` (a subset of `anchor`, `-2`, `1`, `2`), `calorimetry` (`points` or `interval`), `calorimetry_tolerance`, `dilation`, and for `inf` and `sup` a `primal` (`A`, `gamma`, `atoms`), a `dual` (`calorimetry`: pairs of temperature and multiplier; `moments`) and a `claim` (lower and upper limit of the infimum or supremum; `null` if not claimed). Numbers are strings, decimal or fractions, and are read exactly. Either part may be missing.

## Files and use

- `benchmark.json`: all inputs. `check.py`: checking program. `solve.py`: floating-point solver that writes certificates (exchange method with HiGHS). `test_check.py`: correct certificates that must be accepted and 15 incorrect ones that must be rejected. `exponent.py`, `polynomial_fit.py`: numbers quoted above. `results.txt`: output of the checking program.

```
pip install python-flint numpy scipy
python3 check.py certificates/standard.json certificates/interval.json
python3 test_check.py
```

`check.py` needs python-flint only.

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
