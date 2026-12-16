"""First edge a1(c) of the no-tip island and its limit c->0 for several Lambda.
Edges by the boundary-value formulation (fold_bvp.py), continued in c from a coarse forward scan at c=0.06."""
import numpy as np
import fold_bvp as fb
exec(open('p3_map.py').read().split("def row")[0])
def first_edge(L,c):
    taus=np.linspace(0.15,3.0,143); st=[tip(t,c,Lam=L) for t in taus]
    for i in range(len(taus)-1):
        if st[i]!=st[i+1]: return 0.5*(taus[i]+taus[i+1])
cs=[0.06,0.048,0.036,0.024,0.016,0.012,0.008,0.006,0.004,0.003,0.002]
for L in (2.5,3.0,4.0):
    fb.LAM=L; t=first_edge(L,0.06); rows=[]
    for c in cs:
        t,ok=fb.solve_tau(c,t); rows.append((c,t,ok)); print("Lambda",L,"c",c,"a1 %.9f"%t,ok,flush=True)
    r=[(c,t) for c,t,ok in rows if ok and c<=0.016]
    p=np.polyfit([x[0] for x in r],[x[1] for x in r],2)
    print("Lambda %.1f: a1(0) = %.6f (quadratic fit on c<=0.016), slope %.4f; 2/pi = %.6f"%(L,p[2],p[1],2/np.pi),flush=True)
