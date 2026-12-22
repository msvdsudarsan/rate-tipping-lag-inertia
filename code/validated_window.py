"""Theorem 6 (Lambda = 3): rigorous enclosures that decide tipping or return to rest.

Part (a): damping c covered by 20 overlapping intervals in [0.02, 0.06]; for each, four lags
tau0 < tau1 < tau2 < tau3 taken from the computed edges (data/p3_edges.csv). Expected verdicts:
tips, tracks, tips, tracks.
Part (b): c = 0.065 and every lag in [0.68, 1.30], covered adaptively by intervals of w = 1/tau.
Verdicts: 'tips' means the whole enclosure has u > 1 and v >= 0 (Lemma 7); 'tracks' means the whole
enclosure has u < 1 and E + 3(Lambda - lambda) < 2/3 (Lemma 8). Needs python-flint (Arb).
Output: ../data/validated_window.txt
"""
import os, numpy as np
from flint import arb, ctx
import validated_enclosure as ve
import validated_enclosure_lag as vl

here = os.path.dirname(os.path.abspath(__file__))
E = np.loadtxt(os.path.join(here, '..', 'data', 'p3_edges.csv'), delimiter=',', skiprows=1,
               usecols=(0, 1, 2, 3), max_rows=30)
cs, a1, a2, b3 = E.T
out = ['Part (a): Lambda = 3, c-intervals of half-width 0.0010001, lags as exact decimals',
       'c_lo   c_hi   tau0 tau1  tau2  tau3   verdicts (time, bound)']
ok = True
for k in range(20):
    c0 = 0.021 + 0.002 * k
    A1, A2, B3 = (np.interp(c0, cs, y) for y in (a1, a2, b3))
    taus = [0.5, round((A1 + A2) / 2, 3), round((A2 + B3) / 2, 3), round(B3 + 0.2, 3)]
    want = ['tips', 'tracks', 'tips', 'tracks']
    res = []
    for tv, wv in zip(taus, want):
        ctx.prec = 300
        r = ve.run(3, c0, 0.0010001, arb(str(tv)))
        ok &= (r[0] == wv)
        res.append(f"{r[0]}({r[1]:.2f},{r[2]:.4f})")
    out.append(f"{c0-0.001:.3f}  {c0+0.001:.3f}  " + " ".join(f"{t:.3f}" for t in taus) + "   " + " ".join(res))
out.append('Part (a) all as expected: %s' % ok)

c0 = 0.065; wlo, whi = 1 / 1.30, 1 / 0.68
stack = [(wlo + (whi - wlo) * i / 60, wlo + (whi - wlo) * (i + 1) / 60) for i in range(60)]
boxes = []; okb = True
while stack:
    a, b = stack.pop()
    r = vl.run(3, c0, 0, (a + b) / 2, (b - a) / 2 * 1.0000001)
    if r[0] == 'tracks':
        boxes.append((a, b, r[2]))
    elif r[0] == 'tips' or b - a < 1e-4:
        okb = False; out.append('part (b) failure on w in [%r, %r]: %s' % (a, b, r[0]))
    else:
        stack += [(a, (a + b) / 2), ((a + b) / 2, b)]
boxes.sort()
cover = boxes[0][0] <= wlo and boxes[-1][1] >= whi and all(boxes[i][1] >= boxes[i + 1][0] for i in range(len(boxes) - 1))
out.append('Part (b): c = 0.065, lags [0.68, 1.30]: %d intervals, all return to rest: %s, covered: %s, largest bound %.5f'
           % (len(boxes), okb, cover, max(b[2] for b in boxes)))
txt = "\n".join(out) + "\n"
print(txt, end="")
with open(os.path.join(here, '..', 'data', 'validated_window.txt'), 'w') as f:
    f.write(txt)
