"""Check of Theorem 4: the denominator D(Lambda) of the inertial correction
equals -Lc'(theta0), and the integral of w0^2 * dq/dLambda equals 1.

For each shift Lambda, theta0 solves Lc(theta0) = Lambda, the edge solution of the
overdamped model is written through w0(s) = J_nu(a exp(-s/(2 theta0))) / J_nu(a)
with nu = 2 theta0 and a = 2 sqrt(Lambda theta0), and both integrals are computed
by adaptive quadrature. Lc'(theta0) comes from a centred finite difference of the
closed form Lc(tau) = j_{2tau-1,1}^2 / (4 tau). Output: ../data/kappa_identity.txt
"""
import os
import numpy as np
from scipy.special import jv
from scipy.optimize import brentq
from scipy.integrate import quad
from common import j1


def Lc(t):
    return float(j1(2 * t - 1)) ** 2 / (4 * t)


rows = []
for Lam in (2.5, 3.0, 4.0, 5.0):
    th = brentq(lambda t: Lc(t) - Lam, 1e-3, 50, xtol=1e-14)
    nu, a = 2 * th, 2 * np.sqrt(Lam * th)
    w0 = lambda s: jv(nu, a * np.exp(-s / (2 * th))) / jv(nu, a)
    dq_th = lambda s: Lam / th**2 * np.exp(-s / th) * (s / th - 1)
    dq_lam = lambda s: np.exp(-s / th) / th
    D = quad(lambda s: w0(s) ** 2 * dq_th(s), 0, 200, limit=400)[0]
    I = quad(lambda s: w0(s) ** 2 * dq_lam(s), 0, 200, limit=400)[0]
    h = 1e-5
    dLc = (Lc(th + h) - Lc(th - h)) / (2 * h)
    rows.append((Lam, th, D, -dLc, I))

os.makedirs("../data", exist_ok=True)
with open("../data/kappa_identity.txt", "w") as f:
    f.write("Lambda  theta0      D(Lambda)   -Lc'(theta0)  int w0^2 dq/dLambda\n")
    for r in rows:
        f.write("%-6.2f  %.8f  %.8f  %.8f   %.10f\n" % r)
print(open("../data/kappa_identity.txt").read())
