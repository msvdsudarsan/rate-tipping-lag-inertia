"""Validated integration with Lohner's QR method, damping c carried as a state with c'=0.
x'=v, v'=-c v+(x+lam(t))^2-1, lam(t)=Lam(1-exp(-t/tau)), x(0)=-1, v(0)=0, c in [c0-dc, c0+dc].
Set representation S = m + A r (m point, A point matrix, r interval box). Ball arithmetic: python-flint (arb)."""
import sys, numpy as np
from flint import arb, arb_mat, ctx

HALF = None
def unit():  # [0,1]
    return arb(0.5, 0.5)

def lam_coeffs(Tt, W, Lam, K):
    """Taylor coefficients at time Tt of lam(t)=Lam(1-exp(-W t)) and their W-derivatives."""
    E = (-Tt*W).exp()
    lam = [Lam*(1-E)] + [-Lam*E*(-W)**k/arb.fac_ui(k) for k in range(1, K+1)]
    dlam = [Lam*Tt*E] + [-Lam*(-Tt*E*(-W)**k + E*k*(-W)**(k-1)*(-1))/arb.fac_ui(k) for k in range(1, K+1)]
    return lam, dlam

def taylor(X, V, C, Tt, W, Lam, N, seed=None):
    """Taylor coefficients 0..N of (x,v) and, if seed (3x3 list) given, of their derivatives (2 x 3)."""
    lam, dlam = lam_coeffs(Tt, W, Lam, N)
    x=[X]; v=[V]; u=[]
    if seed is not None:
        dx=[[seed[0][j] for j in range(4)]]; dv=[[seed[1][j] for j in range(4)]]; dC=[seed[2][j] for j in range(4)]; dW=[seed[3][j] for j in range(4)]
    for k in range(N):
        u.append(x[k]+lam[k])
        s = sum(u[i]*u[k-i] for i in range(k+1))
        x.append(v[k]/(k+1))
        v.append((-C*v[k] + s - (1 if k==0 else 0))/(k+1))
        if seed is not None:
            dxk=[]; dvk=[]
            for j in range(4):
                ds = 2*sum((dx[i][j]+dlam[i]*dW[j])*u[k-i] for i in range(k+1))
                dCv = dC[j]*v[k] if True else 0
                dvk.append((-dCv - C*dv[k][j] + ds)/(k+1))
                dxk.append(dv[k][j]/(k+1))
            dx.append(dxk); dv.append(dvk)
    if seed is None:
        return x, v
    return x, v, dx, dv

def f(X, V, C, T, W, Lam):
    u = X + Lam*(1-(-T*W).exp())
    return V, -C*V + u*u - 1, u

def inflate(b, rel=1e-2, ab=1e-10):
    return b + arb(0, float(b.rad())*rel + ab + float(abs(b.mid()))*1e-12)

def apriori(X, V, C, W, t0, h, Lam):
    T = t0 + h*unit(); H = h*unit()
    fx, fv, _ = f(X, V, C, t0, W, Lam)
    BX = inflate(X + H*fx, 1, 1e-6); BV = inflate(V + H*fv, 1, 1e-6)
    for it in range(60):
        fx, fv, u = f(BX, BV, C, T, W, Lam)
        NX = X + H*fx; NV = V + H*fv
        if BX.contains(NX) and BV.contains(NV):
            break
        BX = inflate(BX.union(NX), 0.5, 1e-9); BV = inflate(BV.union(NV), 0.5, 1e-9)
    else:
        raise RuntimeError('state enclosure failed')
    # Jacobian enclosure D on [t0,t0+h]: D in I + [0,h] Df(B) D
    _, _, u = f(BX, BV, C, T, W, Lam)
    dudw = Lam*T*(-T*W).exp()
    Df = [[arb(0), arb(1), arb(0), arb(0)], [2*u, -C, -BV, 2*u*dudw]]
    e3 = [arb(0), arb(0), arb(1), arb(0)]; e4 = [arb(0), arb(0), arb(0), arb(1)]
    D = [[inflate((arb(1) if i==j else arb(0)) + arb(0, 0.1), 0, 0) for j in range(4)] for i in range(2)] + [e3, e4]
    for it in range(80):
        ND = [[(arb(1) if i==j else arb(0)) + H*sum(Df[i][k]*D[k][j] for k in range(4)) for j in range(4)] for i in range(2)] + [e3, e4]
        if all(D[i][j].contains(ND[i][j]) for i in range(2) for j in range(4)):
            break
        D = [[inflate(D[i][j].union(ND[i][j]), 0.5, 1e-9) for j in range(4)] for i in range(2)] + [e3, e4]
    else:
        raise RuntimeError('Jacobian enclosure failed')
    return BX, BV, D, T

def hull(m, A, r):
    return [m[i] + sum(A[i][j]*r[j] for j in range(4)) for i in range(4)]

def step(m, A, r, t0, h, Lam, N):
    S = hull(m, A, r)
    BX, BV, DB, T = apriori(S[0], S[1], S[2], S[3], t0, h, Lam)
    hp = [h**k for k in range(N+2)]
    # point image of m
    x, v = taylor(m[0], m[1], m[2], t0, m[3], Lam, N+1)
    xr, vr = taylor(BX, BV, S[2], T, S[3], Lam, N+2)
    mm = [sum(x[k]*hp[k] for k in range(N+1)) + xr[N+1]*hp[N+1],
          sum(v[k]*hp[k] for k in range(N+1)) + vr[N+1]*hp[N+1], m[2], m[3]]
    # Jacobian enclosure over S
    I4 = [[arb(1) if i==j else arb(0) for j in range(4)] for i in range(4)]
    _, _, dx, dv = taylor(S[0], S[1], S[2], t0, S[3], Lam, N+1, seed=I4)
    _, _, dxr, dvr = taylor(BX, BV, S[2], T, S[3], Lam, N+2, seed=DB)
    J = [[sum(dx[k][j]*hp[k] for k in range(N+1)) + dxr[N+1][j]*hp[N+1] for j in range(4)],
         [sum(dv[k][j]*hp[k] for k in range(N+1)) + dvr[N+1][j]*hp[N+1] for j in range(4)],
         I4[2], I4[3]]
    M = [[sum(J[i][k]*A[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    # new basis from QR of mid(M), columns ordered by size of r * column
    Mm = np.array([[float(M[i][j].mid()) for j in range(4)] for i in range(4)])
    rw = np.array([float(r[j].rad()) for j in range(4)])
    order = np.argsort(-np.linalg.norm(Mm, axis=0)*rw)
    Q, _ = np.linalg.qr(Mm[:, order])
    Anew = [[arb(float(Q[i][j])) for j in range(4)] for i in range(4)]
    Ainv = arb_mat(Anew).inv()
    Ci = [[Ainv[i, j] for j in range(4)] for i in range(4)]
    CM = [[sum(Ci[i][k]*M[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    mnew = [arb(mm[i].mid()) for i in range(4)]
    err = [mm[i] - mnew[i] for i in range(4)]
    rnew = [sum(CM[i][j]*r[j] for j in range(4)) + sum(Ci[i][k]*err[k] for k in range(4)) for i in range(4)]
    return mnew, Anew, rnew

def run(Lam, c0, dc, w0, dw, h=0.025, N=24, tmax=60, prec=300):
    """c in [c0-dc, c0+dc], 1/tau in [w0-dw, w0+dw]; c0, dc, w0, dw are exact binary numbers."""
    ctx.prec = prec
    Lam = arb(Lam)
    m = [arb(-1), arb(0), arb(c0), arb(w0)]
    A = [[arb(1) if i==j else arb(0) for j in range(4)] for i in range(4)]
    r = [arb(0), arb(0), arb(0, dc), arb(0, dw)]
    t = arb(0); hq = arb(h)
    third = arb(1)/3; two3 = arb(2)/3
    for n in range(int(round(tmax/h))):
        m, A, r = step(m, A, r, t, hq, Lam, N)
        t = t + hq
        S = hull(m, A, r)
        Et = (-t*S[3]).exp()
        u = S[0] + Lam*(1-Et); V = S[1]
        if u > 1 and V >= 0:
            return 'tips', float(t.mid()), float(u.lower()), float(V.lower()), float(u.rad())
        if n % 8 == 7:
            Eng = V*V/2 + u - u**3*third
            tot = Eng + 3*Lam*Et
            if u < 1 and tot < two3:
                return 'tracks', float(t.mid()), float(tot.upper()), float(u.upper()), float(u.rad())
        if float(u.rad()) > 0.3:
            return 'undecided', float(t.mid()), float(u.mid()), float(u.rad()), 0.0
    return 'undecided', float(t.mid()), float(u.mid()), float(u.rad()), 0.0

