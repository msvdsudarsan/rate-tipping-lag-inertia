"""Validated integration with Lohner's QR method, damping c carried as a state with c'=0.
x'=v, v'=-c v+(x+lam(t))^2-1, lam(t)=Lam(1-exp(-t/tau)), x(0)=-1, v(0)=0, c in [c0-dc, c0+dc].
Set representation S = m + A r (m point, A point matrix, r interval box). Ball arithmetic: python-flint (arb)."""
import sys, numpy as np
from flint import arb, arb_mat, ctx

HALF = None
def unit():  # [0,1]
    return arb(0.5, 0.5)

def lam_coeffs(E, Lam, tau, K):
    return [Lam*(1-E)] + [-Lam*E*(-1/tau)**k/arb.fac_ui(k) for k in range(1, K+1)]

def taylor(X, V, C, E, Lam, tau, N, seed=None):
    """Taylor coefficients 0..N of (x,v) and, if seed (3x3 list) given, of their derivatives (2 x 3)."""
    lam = lam_coeffs(E, Lam, tau, N)
    x=[X]; v=[V]; u=[]
    if seed is not None:
        dx=[[seed[0][j] for j in range(3)]]; dv=[[seed[1][j] for j in range(3)]]; dC=[seed[2][j] for j in range(3)]
    for k in range(N):
        u.append(x[k]+lam[k])
        s = sum(u[i]*u[k-i] for i in range(k+1))
        x.append(v[k]/(k+1))
        v.append((-C*v[k] + s - (1 if k==0 else 0))/(k+1))
        if seed is not None:
            dxk=[]; dvk=[]
            for j in range(3):
                ds = 2*sum(dx[i][j]*u[k-i] for i in range(k+1))
                dCv = dC[j]*v[k] if True else 0
                dvk.append((-dCv - C*dv[k][j] + ds)/(k+1))
                dxk.append(dv[k][j]/(k+1))
            dx.append(dxk); dv.append(dvk)
    if seed is None:
        return x, v
    return x, v, dx, dv

def f(X, V, C, T, Lam, tau):
    u = X + Lam*(1-(-T/tau).exp())
    return V, -C*V + u*u - 1, u

def inflate(b, rel=1e-2, ab=1e-10):
    return b + arb(0, float(b.rad())*rel + ab + float(abs(b.mid()))*1e-12)

def apriori(X, V, C, t0, h, Lam, tau):
    T = t0 + h*unit(); H = h*unit()
    fx, fv, _ = f(X, V, C, t0, Lam, tau)
    BX = inflate(X + H*fx, 1, 1e-6); BV = inflate(V + H*fv, 1, 1e-6)
    for it in range(60):
        fx, fv, u = f(BX, BV, C, T, Lam, tau)
        NX = X + H*fx; NV = V + H*fv
        if BX.contains(NX) and BV.contains(NV):
            break
        BX = inflate(BX.union(NX), 0.5, 1e-9); BV = inflate(BV.union(NV), 0.5, 1e-9)
    else:
        raise RuntimeError('state enclosure failed')
    # Jacobian enclosure D on [t0,t0+h]: D in I + [0,h] Df(B) D
    _, _, u = f(BX, BV, C, T, Lam, tau)
    Df = [[arb(0), arb(1), arb(0)], [2*u, -C, -BV], [arb(0), arb(0), arb(0)]]
    D = [[arb(1) if i==j else arb(0) for j in range(3)] for i in range(3)]
    D = [[inflate(D[i][j] + arb(0, 0.1), 0, 0) for j in range(3)] for i in range(2)] + [[arb(0), arb(0), arb(1)]]
    for it in range(80):
        ND = [[(arb(1) if i==j else arb(0)) + H*sum(Df[i][k]*D[k][j] for k in range(3)) for j in range(3)] for i in range(2)] + [[arb(0),arb(0),arb(1)]]
        if all(D[i][j].contains(ND[i][j]) for i in range(2) for j in range(3)):
            break
        D = [[inflate(D[i][j].union(ND[i][j]), 0.5, 1e-9) for j in range(3)] for i in range(2)] + [[arb(0),arb(0),arb(1)]]
    else:
        raise RuntimeError('Jacobian enclosure failed')
    return BX, BV, D, T

def hull(m, A, r):
    return [m[i] + sum(A[i][j]*r[j] for j in range(3)) for i in range(3)]

def step(m, A, r, t0, h, Lam, tau, N):
    S = hull(m, A, r)
    BX, BV, DB, T = apriori(S[0], S[1], S[2], t0, h, Lam, tau)
    E0 = (-t0/tau).exp(); ET = (-T/tau).exp()
    hp = [h**k for k in range(N+2)]
    # point image of m
    x, v = taylor(m[0], m[1], m[2], E0, Lam, tau, N+1)
    xr, vr = taylor(BX, BV, S[2], ET, Lam, tau, N+2)
    mm = [sum(x[k]*hp[k] for k in range(N+1)) + xr[N+1]*hp[N+1],
          sum(v[k]*hp[k] for k in range(N+1)) + vr[N+1]*hp[N+1], m[2]]
    # Jacobian enclosure over S
    I3 = [[arb(1) if i==j else arb(0) for j in range(3)] for i in range(3)]
    _, _, dx, dv = taylor(S[0], S[1], S[2], E0, Lam, tau, N+1, seed=I3)
    _, _, dxr, dvr = taylor(BX, BV, S[2], ET, Lam, tau, N+2, seed=DB)
    J = [[sum(dx[k][j]*hp[k] for k in range(N+1)) + dxr[N+1][j]*hp[N+1] for j in range(3)],
         [sum(dv[k][j]*hp[k] for k in range(N+1)) + dvr[N+1][j]*hp[N+1] for j in range(3)],
         [arb(0), arb(0), arb(1)]]
    M = [[sum(J[i][k]*A[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    # new basis from QR of mid(M), columns ordered by size of r * column
    Mm = np.array([[float(M[i][j].mid()) for j in range(3)] for i in range(3)])
    rw = np.array([float(r[j].rad()) for j in range(3)])
    order = np.argsort(-np.linalg.norm(Mm, axis=0)*rw)
    Q, _ = np.linalg.qr(Mm[:, order])
    Anew = [[arb(float(Q[i][j])) for j in range(3)] for i in range(3)]
    Ainv = arb_mat(Anew).inv()
    Ci = [[Ainv[i, j] for j in range(3)] for i in range(3)]
    CM = [[sum(Ci[i][k]*M[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    mnew = [arb(mm[i].mid()) for i in range(3)]
    err = [mm[i] - mnew[i] for i in range(3)]
    rnew = [sum(CM[i][j]*r[j] for j in range(3)) + sum(Ci[i][k]*err[k] for k in range(3)) for i in range(3)]
    return mnew, Anew, rnew

def run(Lam, c0, dc, tau, h=0.025, N=24, tmax=60, prec=300):
    ctx.prec = prec
    Lam, tau = arb(Lam), arb(tau)
    m = [arb(-1), arb(0), arb(c0)]
    A = [[arb(1) if i==j else arb(0) for j in range(3)] for i in range(3)]
    r = [arb(0), arb(0), arb(0, dc)]
    t = arb(0); hq = arb(h)
    third = arb(1)/3; two3 = arb(2)/3
    for n in range(int(round(tmax/h))):
        m, A, r = step(m, A, r, t, hq, Lam, tau, N)
        t = t + hq
        S = hull(m, A, r)
        u = S[0] + Lam*(1-(-t/tau).exp()); V = S[1]
        if u > 1 and V >= 0:
            return 'tips', float(t.mid()), float(u.lower()), float(V.lower()), float(u.rad())
        if n % 8 == 7:
            Eng = V*V/2 + u - u**3*third
            tot = Eng + 3*Lam*(-t/tau).exp()
            if u < 1 and tot < two3:
                return 'tracks', float(t.mid()), float(tot.upper()), float(u.upper()), float(u.rad())
        if float(u.rad()) > 0.05:
            return 'undecided', float(t.mid()), float(u.mid()), float(u.rad()), 0.0
    return 'undecided', float(t.mid()), float(u.mid()), float(u.rad()), 0.0
