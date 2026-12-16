"""Fold of the edge curve c_edge(tau) for several Lambda: maximum c*, tau_f, curvature C'', predicted k=8/|C''|."""
import numpy as np, sys
import fold_bvp as fb
out=[]
c0s={2.5:0.0539,3.0:0.0628,4.0:0.0597,5.0:0.0503}; tfs={2.5:0.655,3.0:0.8965,4.0:1.443,5.0:2.020}
for L in (2.5,3.0,4.0,5.0):
    fb.LAM=L; tf=tfs[L]; h=0.0075*tf/0.9
    taus=tf+h*np.arange(-4,5); cs=[]; c0=c0s[L]
    for t in taus:
        c,ok=fb.solve_c(float(t),c0); assert ok,(L,t); cs.append(c); c0=c
    cs=np.array(cs); p=np.polyfit(taus-tf,cs,4); dp=np.polyder(p); r=np.roots(dp); r=r[np.isreal(r)].real; r=r[np.abs(r)<h*5]
    x=r[np.argmin(np.abs(r))]; cst=np.polyval(p,x); c2=np.polyval(np.polyder(p,2),x)
    print("Lambda %.1f  tau_f %.5f  c* %.7f  C'' %.4f  k=8/|C''|=%.3f"%(L,tf+x,cst,c2,8/abs(c2)),flush=True)
