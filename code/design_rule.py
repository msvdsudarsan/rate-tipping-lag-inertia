"""Design rule: lag needed to prevent tipping for a given shift Lambda (overdamped model).
Lambda_c(tau)=j_{2tau-1,1}^2/(4 tau); inverse tau*(Lambda) by root finding; compare with the leading-order rule
tau ~ Lambda + 1/2 - 1.8558 (2 Lambda)^(1/3)."""
import numpy as np, mpmath as mp
from scipy.optimize import brentq
from common import j1
mp.mp.dps=30
a1=1.8557571; a3=1.033150
def jasym(nu): return nu+a1*nu**(1/3)+a3*nu**(-1/3)
def Lc(tau): return float(j1(2*tau-1)**2/(4*tau))
def Lc_asym(tau):
    nu=2*tau-1; return jasym(nu)**2/(4*tau)
print("check of DLMF 10.21.41 (3 terms): nu, exact j, asymptotic j, rel.err")
for nu in (5,19,49,199,999): 
    ex=float(mp.besseljzero(nu,1)); print(nu,ex,jasym(nu),abs(ex-jasym(nu))/ex)
print("\nLambda  tau*(exact)  tau* rule(leading)  rel.err   tau* from 3-term asymptotics")
for L in (3,5,10,20,50,100):
    t=brentq(lambda x: Lc(x)-L, 0.26, 3*L, xtol=1e-12)
    tr=L+0.5-a1*(2*L)**(1/3)   # leading-order rule
    t3=brentq(lambda x: Lc_asym(x)-L, L/3, 2*L, xtol=1e-12) if L>=10 else float('nan')
    print("%5d  %.6f  %.6f  %.2e   %.6f  (rel %.2e)"%(L,t,tr,abs(tr-t)/t,t3,abs(t3-t)/t))
