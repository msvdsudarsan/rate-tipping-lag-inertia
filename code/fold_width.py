"""Window width W=b3-a2 near closure from the BVP, against the fold prediction W^2 = 8 (c*-c)/|C''|."""
import numpy as np
import fold_bvp as fb
data={2.5:(0.65332,0.0539618,-0.8620),3.0:(0.89647,0.0628175,-0.9294),4.0:(1.43905,0.0597964,-1.0017),5.0:(2.01388,0.0504393,-1.0471)}
for L,(tf,cs,c2) in data.items():
    fb.LAM=L
    for dlt in (4e-4,1e-4,2.5e-5):
        c=cs-dlt; Wp=2*np.sqrt(2*dlt/abs(c2))
        ta,oka=fb.solve_tau(c,tf-Wp/2); tb,okb=fb.solve_tau(c,tf+Wp/2)
        W=tb-ta; print("Lambda %.1f  c*-c %.1e  edges %.7f %.7f ok %s %s  W^2/(c*-c) = %.3f  predicted 8/|C''| = %.3f"%(L,dlt,ta,tb,oka,okb,W*W/dlt,8/abs(c2)),flush=True)
