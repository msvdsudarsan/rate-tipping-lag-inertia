"""Edge of the tipping region as a boundary-value problem (Lambda=3).
Unknowns: y(t)=(x,v) on [0,T], and one parameter p (tau or c).
BCs: x(0)=-1, v(0)=0 and l_u.(y(T)-saddle)=0 (projection onto the unstable direction of the final saddle).
Solved forward in time, so no backward amplification of rounding errors."""
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
LAM = 3.0
def make(tau, c, T):
    mu = 0.5*(-c + np.sqrt(c*c + 8.0))
    xs = 1.0 - LAM*(1.0 - np.exp(-T/tau))
    def fun(t, y, p):
        cc = p[0]; tt = tau
        u = y[0] + LAM*(1.0 - np.exp(-t/tt))
        return np.vstack([y[1], -cc*y[1] + u*u - 1.0])
    return fun, mu, xs
def guess_traj(tau, c, T, n=400):
    f = lambda t, s: [s[1], -c*s[1] + (s[0] + LAM*(1-np.exp(-t/tau)))**2 - 1]
    sol = solve_ivp(f, [0, T], [-1, 0], rtol=1e-9, atol=1e-12, dense_output=True, method='DOP853')
    ts = np.linspace(0, T, n)
    ys = sol.sol(ts)
    # past the closest approach to the saddle keep the saddle position
    xs = 1.0 - LAM*(1.0 - np.exp(-ts/tau))
    d = np.hypot(ys[0]-xs, ys[1]); k = int(np.argmin(d[: n//2 + n//4]))
    ys[0, k:] = xs[k:]; ys[1, k:] = 0.0
    return ts, ys
def solve_c(tau, c0, T=None, tol=1e-10):
    T = T or 20.0*tau
    ts, ys = guess_traj(tau, c0, T)
    def bc(ya, yb, p):
        cc = p[0]; mu = 0.5*(-cc + np.sqrt(cc*cc + 8.0)); xs = 1.0 - LAM*(1.0 - np.exp(-T/tau))
        return np.array([ya[0] + 1.0, ya[1], (yb[0]-xs) + 0.5*mu*yb[1]])
    fun, _, _ = make(tau, c0, T)
    sol = solve_bvp(fun, bc, ts, ys, p=[c0], tol=tol, max_nodes=200000)
    return sol.p[0], sol.success
def solve_tau(c, t0, T=None, tol=1e-10):
    """solve for tau at fixed c."""
    Tn = T or 20.0*t0
    # tau enters through t/tau, rescale time s=t/tau in [0,S] with S fixed
    S = 20.0
    mu = 0.5*(-c + np.sqrt(c*c + 8.0))
    def fun(s, y, p):
        tt = p[0]
        u = y[0] + LAM*(1.0 - np.exp(-s))
        return np.vstack([tt*y[1], tt*(-c*y[1] + u*u - 1.0)])
    def bc(ya, yb, p):
        xs = 1.0 - LAM*(1.0 - np.exp(-S))
        return np.array([ya[0] + 1.0, ya[1], (yb[0]-xs) + 0.5*mu*yb[1]])
    ts, ys = guess_traj(t0, c, S*t0)
    ss = ts/t0
    sol = solve_bvp(fun, bc, ss, ys, p=[t0], tol=tol, max_nodes=200000)
    return sol.p[0], sol.success
if __name__ == '__main__':
    for tau0 in (0.6482, 0.7527, 1.0903):
        print('c=0.05, tau guess', tau0, solve_tau(0.05, tau0))
