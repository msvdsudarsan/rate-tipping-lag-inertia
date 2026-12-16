# Rate-induced tipping with lagged forcing and inertia: code and data

This repository holds the code and numerical data behind the article "Rate-induced tipping with lagged forcing and inertia: exact thresholds and a closing window" (S. V. D. S. Madhyannapu). The manuscript itself is not included.

Requirements: Python 3 with numpy, scipy, mpmath and matplotlib. Run every script from the `code/` folder; results go to `../data` and `../figs`, and existing result files are overwritten.

## Quick checks (seconds to a few minutes)
- `t1_check.py`: exact thresholds of Theorems 1 and 2 against bisection on the ODE (Tables II and III).
- `bounds_check.py`: Theorem 3 on 360 lags in [0.002, 6]; checks that the threshold increases and that 2 < Lc(tau) < 2 + 4 tau. Output: `data/bounds_check.txt`.
- `watson_check.py`: Watson's formula for the derivative of a Bessel zero against finite differences, including negative orders.
- `sturm_check.py`, `ratio_check.py`: the sufficient condition of Lemma 3 on 300 random inputs, and the Bessel-zero ratios.
- `design_rule.py`: the shortest safe lag tau*(Lambda) and its large-Lambda expansion.
- `worked_examples.py`: the four worked examples of Sec. VII, each checked by direct integration. Output: `data/worked_examples.txt`.
- `swing_check.py`: the swing-equation thresholds of Table VIII.

## Long runs (full-system integrations; minutes to hours)
- `t2_check.py`, `t2_remainder_scaling.py`: inertial correction (Table IV) and the remainder coefficients.
- `p3_map.py`, `p3_small_c_island.py`, `p3_window_continuation.py`, `p3_cstar_method1.py`, `p3_cstar_method2.py`: the weak-damping map, window width and critical damping c* (Methods 1 and 2).
- `fold_bvp.py`: edges of the tipping region as a boundary-value problem (Method 3); `fold_curve.py`, `fold_all.py`: the edge curve c = C(tau), its maximum c* and C''; `fold_width.py`: measured window width against 8/|C''|; `a1_limit.py`: the edge a1 as c tends to 0.
- `p3_edge_manifold.py`: an earlier backward-integration check of the edges, valid only for small lags and superseded by `fold_bvp.py`.
- `level_check.py`: sensitivity of the classification to the escape level (3, 4, 6).

## Tables and figures
- `make_tables.py` writes the LaTeX tables and `numbers.tex` from the saved results in `data/`.
- `make_figs_aip.py` writes the four figures; `make_figs.py` and `make_graphical_abstract.py` write the alternative figures and the highlight image.

`data/raw` holds the raw outputs behind the c* tables, the fold computations and the remainder coefficients.

## Citation
Please cite the article if you use this code. A versioned archive will be deposited in Zenodo upon acceptance.

## License
MIT (see `LICENSE`).
