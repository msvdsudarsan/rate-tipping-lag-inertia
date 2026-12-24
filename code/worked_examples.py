"""Solved numerical examples of the paper (Section 'Worked examples').
Example 1: design of a lag for a total shift Lambda=5 in the overdamped model.
Example 2: comparison with the peak-rate bound of the ramp that stops.
Example 3: inertial correction of the design lag (Lambda=5, c=10), checked on the full system.
Example 4: unit conversion of the swing equation with the published data of generator 1
of the two-area test system (H = 6.5 s, 60 Hz; Cui, Li and Tomsovic 2021, Tables A6 and A8).
The governor results of Example 4 and Table X are produced by swing_tgov1.py.
Writes ../data/worked_examples.txt"""
import numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from common import j1, Lam_c_bessel, tips_filtered, Lam_c_ramp, tips_ramp
from t2_check import theta0, kappa, tip_full, bis

out = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

def max_u(tau, Lam, T=None):
    T = T or 60*tau+60
    s = solve_ivp(lambda t, u: [u[0]**2-1+(Lam/tau)*np.exp(-t/tau)], [0, T], [-1.0],
                  rtol=1e-12, atol=1e-14, method='DOP853', dense_output=True,
                  events=[lambda t, u: u[0]-1.0])
    i = np.argmax(s.y[0]); return s.y[0, i], s.t[i], len(s.t_events[0]) > 0

def m_c(Lam):
    """smallest ramp rate Q of a ramp that stops whose critical shift equals Lam (Lc(Q) decreasing in Q)."""
    return brentq(lambda Q: Lam_c_ramp(Q)-Lam, 1+1e-9, 1e6, xtol=1e-14)

# ---------- Example 1 ----------
Lam = 5.0
p("EXAMPLE 1: total shift Lambda = 5, overdamped model")
p(" instantaneous step: u jumps from -1 to", -1+Lam, "> 1, so the system tips (threshold 2)")
ts = theta0(Lam)
p(" smallest safe lag tau* = %.6f  (root of j_{2tau-1,1}^2/(4 tau) = 5)" % ts)
for tau in [1.5, 1.9, 2.0, 2.5]:
    nu = 2*tau-1; j = float(j1(nu)); Lc = j*j/(4*tau)
    um, tm, tip = max_u(tau, Lam)
    p("  tau=%.2f nu=%.2f j_nu1=%.6f Lc=%.6f  Lambda<Lc? %s  ODE: max u=%.4f at t=%.3f tips=%s"
      % (tau, nu, j, Lc, Lam < Lc, um, tm, tip))
p(" safety margin at tau=2: Lc(2)/5 - 1 = %.4f" % (Lam_c_bessel(2.0)/Lam-1))

# ---------- Example 2 ----------
p("EXAMPLE 2: peak-rate bound (ramp that stops is the fastest-to-tip input of given total shift)")
mc = m_c(Lam); T = Lam/mc
p(" ramp that stops with total shift 5 tips iff Q > m_c(5) = %.6f ; ramp duration %.6f" % (mc, T))
p("   check: tips_ramp(1.001 m_c)=%s, tips_ramp(0.999 m_c)=%s" % (tips_ramp(1.001*mc, Lam), tips_ramp(0.999*mc, Lam)))
tp = Lam/mc
p(" a design that only keeps the peak rate Lambda/tau below m_c needs tau >= %.6f ; exact tau* = %.6f ; ratio %.4f"
  % (tp, ts, tp/ts))
p("   tau   Lc(tau)   peak rate Lc/tau   m_c(Lc)   ratio peak/m_c")
for tau in [0.25, 0.5, 1.0, 2.0, 5.0, 10.0]:
    Lc = Lam_c_bessel(tau); m = m_c(Lc)
    p("  %5.2f  %.6f  %.6f  %.6f  %.4f" % (tau, Lc, Lc/tau, m, Lc/tau/m))

# ---------- Example 3 ----------
p("EXAMPLE 3: inertia, Lambda=5, c=10")
c = 10.0
th0 = ts; k, den = kappa(Lam, th0)
pred = c*th0 + k/c
p(" theta0=%.8f kappa=%.6f (adjoint denominator %.4f)" % (th0, k, den))
p(" overdamped lag c*theta0 = %.6f ; corrected c*theta0+kappa/c = %.6f" % (c*th0, pred))
full = bis(lambda t: tip_full(t*c, c, Lam), 0.8*th0, 1.4*th0, n=36)*c
p(" full 3-D system, bisection (36 steps): tau* = %.6f" % full)
p(" error of overdamped value %.2e ; error of corrected value %.2e" % (c*th0-full, pred-full))

# ---------- Example 4 ----------
p("EXAMPLE 4: swing equation in physical units, generator 1 of the two-area test system")
p(" data: Cui, Li and Tomsovic (2021), Tables A6 and A8; 60 Hz rating of the ANDES case file kundur_full.json")
p(" (the governor results of Example 4 and Table X come from swing_tgov1.py)")
H, f, Pmax = 6.5, 60.0, 1.0
ws = 2*np.pi*f; t0 = np.sqrt(2*H/(ws*Pmax))
p(" H=%.1f s, f=%.0f Hz, Pmax=%.1f p.u. -> time unit t0=sqrt(2H/(omega_s Pmax)) = %.4f s" % (H, f, Pmax, t0))
for tau in [0.5, 1.0, 2.0, 4.0]:
    p("  dimensionless lag %.2f = %.3f s" % (tau, tau*t0))
ds = np.arcsin(0.9); Om = np.sqrt(np.cos(ds))
p(" small-oscillation frequency at P=0.9: %.4f (dimensionless) = %.3f Hz ; period %.3f s" % (Om, Om/(2*np.pi*t0), 2*np.pi*t0/Om))
for cc in [0.05, 0.15]:
    p("  damping c=%.2f -> damping ratio c/(2 Omega) = %.4f" % (cc, cc/(2*Om)))
for cc, rc in [(0.15, 0.92), (0.05, 0.6905)]:
    p("  c=%.2f, no lag: r_c=%.4f, 12-88%% rise time 2/r_c = %.3f = %.3f s" % (cc, rc, 2/rc, 2/rc*t0))
open('../data/worked_examples.txt', 'w').write('\n'.join(out)+'\n')
