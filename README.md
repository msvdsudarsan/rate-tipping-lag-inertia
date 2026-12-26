# Rate-induced tipping with lagged forcing and inertia: code and data

This repository holds the code and numerical data behind the article "Rate-induced tipping with lagged forcing and inertia: exact thresholds and a closing window" (S. V. D. S. Madhyannapu). The manuscript itself is not included.

Requirements: Python 3 with numpy, scipy, mpmath and matplotlib; `validated_window.py` also needs python-flint (ball arithmetic). The exact versions used are pinned in `requirements.txt` (Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1, matplotlib 3.11.2, python-flint 0.9.0); install them with `pip install -r requirements.txt`. Run every script from the `code/` folder; results go to `../data` and `../figs`, and existing result files are overwritten.

To reproduce the rigorous enclosures of Theorem 6 in one command, from the repository root:

    pip install -r requirements.txt && cd code && python3 validated_window.py

The log `data/validated_window.txt` lists every run: 80 runs cover the dampings [0.02, 0.06] for part (a), and 78 runs cover the lags [0.68, 1.30] at c = 0.065 for part (b).

## What the article shows
The article studies rate-induced tipping in the shifted saddle-node normal form u' = u^2 - 1 + q(t) when the input does not reach the system as an ideal step or ramp but passes through a first-order lag, as happens with a turbine, a governor, an actuator or a thermal mass, and when the system also has inertia. Its main results are:

- **Exact threshold for a lagged step (Theorem 2).** For tau lambda' = Lambda - lambda, with q = lambda' in the shifted saddle-node equation, the system tips exactly when the total shift exceeds Lc(tau) = j^2_{2tau-1,1}/(4 tau), where j_{nu,1} is the first positive zero of the Bessel function J_nu. The closed form agrees with direct integration of the model to about 10^-13.
- **Bounds and monotonicity (Theorem 3).** 2 < Lc(tau) < 2 + 4 tau, and Lc increases strictly with the lag for every tau > 0. Inverted, this gives the shortest safe lag for a given shift: 1.935 time units for a shift of 5. In Table IX, this is below the corresponding peak-rate-based design lag by factors ranging from 1.43 to 2.69.
- **Inertia with strong damping (Theorems 4 and 5).** The critical scaled lag is theta0 + kappa(Lambda)/c^2 + O(c^-4), with kappa given by an adjoint integral whose denominator equals -Lc'(theta0) and is never zero (Corollary 1 shows Lc' > 0). kappa is positive at every shift computed (64 shifts between 2.25 and 18); positivity for every shift is not proved. Theorem 4 proves this for the slow-manifold model; Theorem 5 proves it for the full second-order system, using Fenichel's slow manifold and its fibres (Appendix C of the article). In the worked example the correction lowers the relative error of the leading-order lag from 2.9 x 10^-3 to 7.6 x 10^-5.
- **Inertia with weak damping (Theorem 6, Proposition 1).** A window of dangerous lags appears between two safe ranges. For Lambda = 3, Theorem 6 proves that it exists for every damping in [0.02, 0.06] and that every lag in [0.68, 1.30] is safe at c = 0.065, so within these lags the window closes between the two dampings; the proof uses rigorous enclosures of finitely many solutions in ball arithmetic together with two exact criteria (runaway, Lemma 7; return to rest, Lemma 8). The critical damping c*(Lambda), the single maximum of the edge curve and its non-degeneracy are computed, not proved; under the non-degeneracy condition the width of the window follows a square-root law, and the predicted width constants agree with the measured ones to within 0.1% (Lambda = 2.5, 3, 4) and 0.4% (Lambda = 5).
- **Application (Example 4).** A swing equation built on the published data of generator 1 and its TGOV1 turbine-governor in the Kundur two-area test system (Cui, Li and Tomsovic, IEEE Trans. Power Syst. 36, 1373, 2021). In the reduced single-machine--infinite-bus (SMIB) swing-equation example, without governor dynamics the machine loses synchronism when its power setpoint rises in less than 0.39 s (damping ratio 4.5%) or 0.26 s (9.2%); the 0.49 s TGOV1 governor time constant used in that reduced model prevents this at every tested ramp rate, by factors of about 2.7 and 4.0 relative to the shortest safe lag.

## Which script gives which result
- Fig. 1 (exact thresholds), Tables II and III: `t1_check.py`, `bounds_check.py`, then `make_figs_aip.py`.
- Fig. 2 (inertial correction), Table IV: `t2_check.py`, `t2_remainder_scaling.py`; the identity D = -Lc'(theta0) of Theorem 4: `kappa_identity_check.py`; the order-eps^2 estimates in the proof of Theorem 5: `full_system_check.py`.
- Theorem 6 (window proof): `validated_window.py`, which uses `validated_enclosure.py` and `validated_enclosure_lag.py`; output `data/validated_window.txt`.
- Fig. 3 (window of dangerous lags), Tables V to VII: `p3_map.py`, `p3_window_continuation.py`, `p3_cstar_method1.py`, `p3_cstar_method2.py`, `fold_bvp.py`, `fold_curve.py`, `fold_all.py`, `fold_width.py`.
- Fig. 4 and Table VIII (swing equation): `swing_check.py`.
- Table IX (peak-rate design): `design_rule.py`.
- Examples 1 to 3 and the unit conversions of Example 4: `worked_examples.py`.
- Example 4 (governor results) and Table X (two-area test system and its governor): `swing_tgov1.py`.
- Sign of kappa (Sec. IV and Appendix B): `kappa_sign_scan.py`.

## Suggested order
1. `t1_check.py`, `bounds_check.py`, `ratio_check.py`, `sturm_check.py`, `watson_check.py`, `kappa_identity_check.py`, `kappa_sign_scan.py`, `full_system_check.py`, `validated_window.py` (exact results).
2. `worked_examples.py`, `design_rule.py`, `swing_check.py`, `swing_tgov1.py` (worked examples and application).
3. The long runs below, then `make_tables.py` and `make_figs_aip.py`.

## Quick checks (seconds to a few minutes)
Measured wall-clock times on a 4-core Linux machine: `worked_examples.py`, `bounds_check.py`, `ratio_check.py` about 5 s each; `t1_check.py` about 10 s; `sturm_check.py` about 20 s; `watson_check.py` about 30 s; `kappa_identity_check.py` about 3 s; `kappa_sign_scan.py` about 5 s; `full_system_check.py` about 4 s; `validated_window.py` about 2.5 min; `swing_check.py` about 70 s; `swing_tgov1.py` about 80 s; `design_rule.py` about 3 min.

- `t1_check.py`: exact thresholds of Theorems 1 and 2 against bisection on the ODE (Tables II and III).
- `bounds_check.py`: Theorem 3 on 360 lags in [0.002, 6]; checks that the threshold increases and that 2 < Lc(tau) < 2 + 4 tau. Output: `data/bounds_check.txt`.
- `watson_check.py`: Watson's formula for the derivative of a Bessel zero against finite differences, including negative orders.
- `sturm_check.py`, `ratio_check.py`: the sufficient condition of Lemma 3 on 300 random inputs, and the Bessel-zero ratios.
- `kappa_identity_check.py`: the denominator of Theorem 4 against -Lc'(theta0) for four shifts. Output: `data/kappa_identity.txt`.
- `validated_window.py`: Theorem 6. Each run encloses the exact solution for a whole interval of dampings (part a) or of lags (part b) and stops when Lemma 7 or Lemma 8 holds on the whole enclosure; 80 runs for part (a), 78 for part (b). Output: `data/validated_window.txt`.
- `full_system_check.py`: Steps 1 and 3 of the proof of Theorem 5; the slow-manifold error and the gap to the reduced model, both divided by eps^2 = c^-4, settle to constants for c = 10, 20, 40. Output: `data/full_system_check.txt`.
- `design_rule.py`: the shortest safe lag tau*(Lambda) and its large-Lambda expansion.
- `worked_examples.py`: Examples 1 to 3 of Sec. VII, each checked by direct integration, and the conversion of Example 4 to seconds with the published data of generator 1 (H = 6.5 s, 60 Hz). Output: `data/worked_examples.txt`.
- `kappa_sign_scan.py`: kappa of Theorem 4 by quadrature at 64 shifts between 2.25 and 18. Output: `data/kappa_sign_scan.txt`.
- `swing_check.py`: the swing-equation thresholds of Table VIII.
- `swing_tgov1.py`: the governor results of Example 4 with generator 1 and the TGOV1 governor of the Kundur two-area test system, data from Cui, Li and Tomsovic, IEEE Trans. Power Syst. 36, 1373 (2021), Tables A6 and A8 (Table X of the article); output in `data/swing_tgov1.txt`.

## Long runs (full-system integrations; minutes to hours)
- `t2_check.py`, `t2_remainder_scaling.py`: inertial correction (Table IV) and the remainder coefficients.
- `p3_map.py`, `p3_small_c_island.py`, `p3_window_continuation.py`, `p3_cstar_method1.py`, `p3_cstar_method2.py`: the weak-damping map, window width and critical damping c* (Methods 1 and 2).
- `fold_bvp.py`: edges of the tipping region as a boundary-value problem (Method 3); `fold_curve.py`, `fold_all.py`: the edge curve c = C(tau), its maximum c* and C''; `fold_width.py`: measured window width against 8/|C''|; `a1_limit.py`: the edge a1 as c tends to 0.
- `p3_edge_manifold.py`: an earlier backward-integration check of the edges, valid only for small lags and superseded by `fold_bvp.py`.
- `level_check.py`: sensitivity of the classification to the escape level (3, 4, 6).

## Tables and figures
- `make_tables.py` writes the LaTeX tables (`tab_*.tex`) and `numbers.tex` from the saved results in `data/`. It writes them to the repository root, one level above `code/`. To rebuild the article with regenerated tables, copy these `.tex` files into the folder that holds the article source before compiling.
- `make_figs_aip.py` writes the four figures of the article; run `make_tables.py` first, because Fig. 3 reads `numbers.tex`. `make_figs.py` writes alternative versions of the figures.
- `make_graphical_abstract.py` writes the highlight image, `figs/highlight_image.tif` and `figs/highlight_image.jpg`, at 8.0139 in by 6.2739 in and 300 dpi.
- The figure scripts create the `figs/` folder if it does not exist.

`data/raw` holds the raw outputs behind the c* tables, the fold computations and the remainder coefficients.

## Citation
Please cite the article if you use this code. The code and data used in the paper are archived in Zenodo as release v1.0.0, https://doi.org/10.5281/zenodo.25626293.

## License
MIT (see `LICENSE`).
