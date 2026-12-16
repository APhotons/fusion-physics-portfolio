import time, numpy as np
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics
R0,A,B0,IP,K=6.2,2.0,5.3,15e6,1.7
Pw=PolyProfiles.power; Pl=np.polynomial.Polynomial
def hol(h,m):  # (h + x^2)(1 - x^m): hollow current, h sets the central value
    return (Pl([h,0,1])*Pl(Pw(m,1))).coef
cases={"(x2-0.2)(1-x4)":hol(-0.2,4),"(x2-0.4)(1-x4)":hol(-0.4,4),"(x2-0.4)(1-x6)":hol(-0.4,6)}
for name,fF in cases.items():
  for d in (0.33,-0.33):
    t=time.time()
    try:
      eq=solve_equilibrium(MillerBoundary(R0,A,K,d),193,IP,0.65,B0,PolyProfiles(Pw(1,1),fF),R0=R0,a=A)
      g,_,_=diagnostics(eq)
      print(name,d,f"q0={g['q0']:.3f} q95={g['q95']:.3f} bN={g['betaN']:.2f} li3={g['li3']:.3f} it={eq.meta['iterations']} t={time.time()-t:.1f}",flush=True)
    except Exception as e: print(name,d,"fail",e)
