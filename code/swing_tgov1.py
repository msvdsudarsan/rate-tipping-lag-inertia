"""Swing equation driven through the TGOV1 turbine-governor of the two-area test system.

Data (generator 1 and its governor): M = 2H = 13 s, fn = 60 Hz, R = 0.05, T1 = 0.49 s,
T2 = 2.1 s, T3 = 7 s, VMIN = 0.4, VMAX = 33 (Cui, Li and Tomsovic, IEEE Trans. Power Syst. 36,
1373 (2021), Tables A6 and A8; case file kundur_full.json of the ANDES package,
version of commit 0298a9f, https://github.com/CURENT/andes/blob/0298a9f/andes/cases/kundur/kundur_full.json).
Damping ratios 4.53 % and 9.22 %: the two least-damped modes in Table III of the same paper.
Single machine against a strong grid with transfer limit Pmax (machine base), setpoint raised
from 0.4 to 0.9 per unit by a tanh ramp. Loss of synchronism = rotor angle crossing pi.
Output: ../data/swing_tgov1.txt (about 80 s)."""
import numpy as np
from scipy.integrate import solve_ivp
H, FN = 6.5, 60.0; WS = 2*np.pi*FN
R, T1B, T2, T3, VMIN, VMAX = 0.05, 0.49, 2.1, 7.0, 0.4, 33.0
ZETAS = [0.0453, 0.0922]

def setup(Pmax):
    t0 = np.sqrt(2*H/(WS*Pmax)); P1 = 0.9/Pmax
    return t0, 0.4/Pmax, P1, (1-P1**2)**0.25

def run(r, c, mode, Pmax=1.0, T1=T1B):
    """1 if the rotor angle crosses pi, else 0. Time in units of t0."""
    t0, P0, P1, _ = setup(Pmax)
    Pin = lambda s: P0+(P1-P0)*0.5*(1+np.tanh(r*s))
    g = 1/(R*t0*WS)/Pmax                   # droop gain on d(delta)/ds
    a1, a3, k = T1/t0, T3/t0, T2/T3
    lo, hi = VMIN/Pmax, VMAX/Pmax
    def f(s, y):
        d, w, x1, z = y
        if mode == 'none':
            Pm, dx1, dz = Pin(s), 0.0, 0.0
        else:
            pd = Pin(s)-(g*w if mode == 'tgov1' else 0.0)
            dx1 = (pd-x1)/a1
            if (x1 <= lo and dx1 < 0) or (x1 >= hi and dx1 > 0): dx1 = 0.0   # anti-windup
            if mode == 'lag': Pm, dz = x1, 0.0
            else: Pm, dz = k*(x1-z)+z, (x1-z)/a3
        return [w, -c*w+Pm-np.sin(d), dx1, dz]
    ev = lambda s, y: y[0]-np.pi; ev.terminal = True
    S0, S1 = 12/r+10, 12/r+60.0/t0
    sol = solve_ivp(f, [-S0, S1], [np.arcsin(P0), 0.0, P0, P0], events=ev,
                    rtol=1e-9, atol=1e-11, method='LSODA', max_step=2.0)
    return 1 if len(sol.t_events[0]) > 0 else 0

def transitions(c, mode, rg, Pmax=1.0):
    st = [run(r, c, mode, Pmax) for r in rg]; out = []
    for i in range(len(rg)-1):
        if st[i] != st[i+1]:
            a, b = rg[i], rg[i+1]; sa = st[i]
            for _ in range(20):
                m = np.sqrt(a*b)
                if run(m, c, mode, Pmax) == sa: a = m
                else: b = m
            out.append((float(np.sqrt(a*b)), 'safe->slip' if sa == 0 else 'slip->safe'))
    return float(np.mean(st)), out

if __name__ == '__main__':
    L = []
    t0, P0, P1, wn = setup(1.0)
    L.append(f'Pmax = 1: t0 = {t0:.5f} s, T1/t0 = {T1B/t0:.3f}, T3/t0 = {T3/t0:.3f}, droop gain = {1/(R*t0*WS):.4f}, wn = {wn:.4f}')
    L.append('A. Critical ramp rate (70 rates in [0.03, 60]; rise time 12-88 % = 2 t0 / r)')
    for z in ZETAS:
        c = 2*z*wn
        for mode in ['none', 'lag', 'tgov1']:
            fr, out = transitions(c, mode, np.geomspace(0.03, 60, 70))
            txt = '; '.join(f'{b} at r = {a:.4f} (rise {2*t0/a:.3f} s)' for a, b in out) or 'no slip at any tested rate'
            L.append(f'  zeta = {z}, c = {c:.4f}, {mode:5s}: slip fraction {fr:.3f}; {txt}')
    L.append('B. Shortest T1 with no slip for rise times 6 ms to 0.74 s (16 rates in [0.5, 60])')
    rg = np.geomspace(0.5, 60, 16)
    for z in ZETAS:
        c = 2*z*wn
        for mode in ['lag', 'tgov1']:
            a, b = 0.005, T1B
            if not any(run(r, c, mode, 1.0, a) for r in rg):
                L.append(f'  zeta = {z}, {mode:5s}: no slip even at T1 = {a} s'); continue
            for _ in range(18):
                m = 0.5*(a+b)
                if any(run(r, c, mode, 1.0, m) for r in rg): a = m
                else: b = m
            T = 0.5*(a+b)
            L.append(f'  zeta = {z}, {mode:5s}: critical T1 = {T:.4f} s (tau = {T/t0:.3f}), benchmark T1 / critical = {T1B/T:.2f}')
    L.append('C. Sensitivity to Pmax (30 rates in [0.03, 60])')
    for pm in [0.95, 1.0, 1.25, 1.5]:
        t0p, _, _, wnp = setup(pm)
        for z in ZETAS:
            c = 2*z*wnp
            res = {m: transitions(c, m, np.geomspace(0.03, 60, 30), pm) for m in ['none', 'lag']}
            txt = ', '.join(f"{m}: " + ('; '.join(f'{b} at r = {a:.3f} (rise {2*t0p/a:.3f} s)' for a, b in v[1]) or 'no slip') for m, v in res.items())
            L.append(f'  Pmax = {pm}, tau = {T1B/t0p:.3f}, zeta = {z}: {txt}')
    open('../data/swing_tgov1.txt', 'w').write('\n'.join(L)+'\n')
    print('\n'.join(L))
