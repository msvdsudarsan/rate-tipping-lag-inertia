"""Check of Theorem 3 on a grid: Lc(tau) increasing, and 2 < Lc(tau) < 2 + 4 tau.
Writes ../data/bounds_check.txt"""
import numpy as np
from common import Lam_c_bessel
ts = np.concatenate([np.linspace(0.002, 0.5, 250), np.linspace(0.5, 6, 111)[1:]])
L = np.array([Lam_c_bessel(t) for t in ts])
d = np.diff(L)
with open('../data/bounds_check.txt', 'w') as f:
    f.write(f'grid points: {len(ts)}, tau in [{ts[0]}, {ts[-1]}]\n')
    f.write(f'strictly increasing on grid: {bool((d > 0).all())}, smallest increment {d.min():.6e}\n')
    f.write(f'Lc > 2 everywhere: {bool((L > 2).all())}\n')
    f.write(f'Lc < 2 + 4 tau everywhere: {bool((L < 2 + 4*ts).all())}\n')
print(open('../data/bounds_check.txt').read())
