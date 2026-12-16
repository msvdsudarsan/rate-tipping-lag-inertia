import numpy as np, sys
from fold_bvp import solve_c
taus = np.round(np.arange(0.80, 1.0001, 0.02), 4)
c0 = 0.0625; res = []
for t in taus:
    c, ok = solve_c(t, c0); res.append((t, c, ok)); c0 = c
    print("tau %.4f  c_edge %.10f  ok %s" % (t, c, ok), flush=True)
