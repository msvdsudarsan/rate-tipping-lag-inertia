"""Check of Steps 1 and 3 in the proof of Theorem 5 (full inertial system).

In slow time s = t/c with y = c v, q = (Lambda - lambda)/theta and eps = 1/c^2,
the full system reads
    u' = y + q,   eps y' = u^2 - 1 - y,   q' = -q/theta,
started from (u, y, q) = (-1, 0, Lambda/theta). At Lambda = 3 and theta = theta0
the script measures, on 0.25 <= s <= 2,
  (1) max |y - [u^2 - 1 - 2 eps u (u^2 - 1 + q)]| / eps^2  (slow manifold to first order),
  (2) max |u - u_red| / eps^2, where u_red solves the reduced model
      u' = (1 - 2 eps u)(u^2 - 1 + q) from u = -1 (base-point shift and slow-flow error).
Both ratios settle to constants as c grows, so both gaps are of order eps^2.
Output: ../data/full_system_check.txt
"""
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from common import j1


def Lc(t):
    return float(j1(2 * t - 1)) ** 2 / (4 * t)


Lam = 3.0
th = brentq(lambda t: Lc(t) - Lam, 1e-3, 50, xtol=1e-14)
S = np.linspace(0.25, 2.0, 8)
lines = [f"Lambda = {Lam}, theta0 = {th:.12f}",
         "c     eps      ratio(1)   ratio(2)"]
for c in (10, 20, 40):
    eps = c ** -2.0

    def full(s, z):
        u, y = z
        q = Lam / th * np.exp(-s / th)
        return [y + q, (u * u - 1 - y) / eps]

    def red(s, z):
        u = z[0]
        q = Lam / th * np.exp(-s / th)
        return [(1 - 2 * eps * u) * (u * u - 1 + q)]

    a = solve_ivp(full, [0, 2], [-1.0, 0.0], method='Radau', rtol=1e-12, atol=1e-14, t_eval=S)
    b = solve_ivp(red, [0, 2], [-1.0], method='DOP853', rtol=1e-12, atol=1e-14, t_eval=S)
    u, y = a.y
    q = Lam / th * np.exp(-S / th)
    r1 = np.max(np.abs(y - ((u * u - 1) - 2 * eps * u * (u * u - 1 + q)))) / eps ** 2
    r2 = np.max(np.abs(u - b.y[0])) / eps ** 2
    lines.append(f"{c:<5d} {eps:.2e}  {r1:9.3f}  {r2:9.3f}")

out = "\n".join(lines) + "\n"
print(out, end="")
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, '..', 'data', 'full_system_check.txt'), 'w') as f:
    f.write(out)
