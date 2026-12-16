import numpy as np, sys
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics
R0,A,B0,IP,K=6.2,2.0,5.3,15e6,1.7
Pw=PolyProfiles.power; Pl=np.polynomial.Polynomial
for bp in (0.1, 0.3, 2.0):
  for h in (-0.1, 0.3, 1.0, 5.0):
    fF=(Pl([h,0,1])*Pl(Pw(4,1))).coef
    eq=solve_equilibrium(MillerBoundary(R0,A,K,0.33),193,IP,bp,B0,PolyProfiles(Pw(1,1),fF),R0=R0,a=A)
    print(bp,h,f"q0={eq.q_axis():.3f} conv={eq.meta['final_change']:.1e}",flush=True)
