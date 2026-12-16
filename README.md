# Rate-induced tipping with lagged forcing and inertia: code and data

This repository holds the code and numerical data behind the article "Rate-induced tipping with lagged forcing and inertia: exact thresholds and a closing window" (S. V. D. S. Madhyannapu). The manuscript itself is not included.

Requirements: Python 3 with numpy, scipy, mpmath and matplotlib. Tested with Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1 and matplotlib 3.11.2. Run every script from the `code/` folder; results go to `../data` and `../figs`, and existing result files are overwritten.

## Suggested order
1. `t1_check.py`, `bounds_check.py`, `ratio_check.py`, `sturm_check.py`, `watson_check.py` (exact results).
2. `worked_examples.py`, `design_rule.py`, `swing_check.py`, `swing_tgov1.py` (worked examples and application).
3. The long runs below, then `make_tables.py` and `make_figs_aip.py`.

## Quick checks (seconds to a few minutes)
Measured wall-clock times on a 4-core Linux machine: `worked_examples.py`, `bounds_check.py`, `ratio_check.py` about 5 s each; `t1_check.py` about 10 s; `sturm_check.py` about 20 s; `watson_check.py` about 30 s; `swing_check.py` about 70 s; `swing_tgov1.py` about 80 s; `design_rule.py` about 3 min.

- `t1_check.py`: exact thresholds of Theorems 1 and 2 against bisection on the ODE (Tables II and III).
- `bounds_check.py`: Theorem 3 on 360 lags in [0.002, 6]; checks that the threshold increases and that 2 < Lc(tau) < 2 + 4 tau. Output: `data/bounds_check.txt`.
- `watson_check.py`: Watson's formula for the derivative of a Bessel zero against finite differences, including negative orders.
- `sturm_check.py`, `ratio_check.py`: the sufficient condition of Lemma 3 on 300 random inputs, and the Bessel-zero ratios.
- `design_rule.py`: the shortest safe lag tau*(Lambda) and its large-Lambda expansion.
- `worked_examples.py`: the four worked examples of Sec. VII, each checked by direct integration. Output: `data/worked_examples.txt`.
- `swing_check.py`: the swing-equation thresholds of Table VIII.
- `swing_tgov1.py`: Example 4 with generator 1 and the TGOV1 governor of the Kundur two-area test system, data from Cui, Li and Tomsovic, IEEE Trans. Power Syst. 36, 1373 (2021), Tables A6 and A8 (Table X of the article); output in `data/swing_tgov1.txt`.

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
Please cite the article if you use this code. A versioned archive will be deposited in Zenodo upon acceptance.

## License
MIT (see `LICENSE`).
