"""Sign of the inertial correction kappa(Lambda) of Theorem 4.

kappa = N/D with N = int_0^inf w0^2 d(u0^2)/ds ds = -1 + 2 int_0^inf w0^2 u0^3 ds
and D = int_0^inf w0^2 d_theta q ds = -Lc'(theta0) < 0, where u0 = -w0'/w0 is the
edge solution of the overdamped model at theta = theta0, Lc(theta0) = Lambda.
The script evaluates kappa by quadrature on a grid of shifts in [2.25, 18] and reports
its sign. Closer to Lambda = 2 the lag theta0 tends to 0 and this quadrature loses accuracy.
Output: ../data/kappa_sign_scan.txt
"""
import numpy as np, mpmath as mp
from scipy.special import jv, jvp
from scipy.optimize import brentq
from scipy.integrate import quad


def Lc(th):
    nu = 2*th - 1
    if nu >= 0:
        z = float(mp.besseljzero(nu, 1))
    else:  # mpmath does not accept negative orders; j_{nu,1} < j_{0,1} for nu < 0
        z = brentq(lambda x: jv(nu, x), 1e-9, 2.4049)
    return z**2/(4*th)


def theta0(L):
    return brentq(lambda t: Lc(t) - L, 1e-3, L + 5)


def kappa(L):
    th = theta0(L); nu = 2*th; a = 2*np.sqrt(L*th); Ja = jv(nu, a)
    smax = 2*th*np.log(a*1e10)
    w = lambda s: jv(nu, a*np.exp(-s/(2*th)))/Ja
    def u(s):
        xi = a*np.exp(-s/(2*th))
        return jvp(nu, xi)*xi/(2*th)/jv(nu, xi)
    N = -1 + 2*quad(lambda s: w(s)**2*u(s)**3, 0, smax, limit=500)[0]
    D = quad(lambda s: w(s)**2*(L/th**2)*np.exp(-s/th)*(s/th - 1), 0, smax, limit=500)[0]
    return N/D, D


out = []
for L in [2.5, 3, 4, 5]:
    k, D = kappa(L)
    out.append("Lambda=%.2f  kappa=%.6f  D=%.6f" % (L, k, D))
Ls = np.linspace(2.25, 18, 64)
ks = np.array([kappa(L)[0] for L in Ls])
out.append("grid: %d shifts in [%.2f, %.2f]" % (len(Ls), Ls[0], Ls[-1]))
out.append("all kappa > 0: %s" % bool((ks > 0).all()))
out.append("smallest kappa = %.4f at Lambda = %.3f; largest = %.4f at Lambda = %.3f"
           % (ks.min(), Ls[ks.argmin()], ks.max(), Ls[ks.argmax()]))
for L, k in zip(Ls, ks):
    out.append("%.4f %.6f" % (L, k))
open('../data/kappa_sign_scan.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out[:8]))
