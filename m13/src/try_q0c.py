import numpy as np
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics
R0,A,B0,IP,K=6.2,2.0,5.3,15e6,1.7
Pw=PolyProfiles.power; Pl=np.polynomial.Polynomial
x=np.array([0.0,0.02,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95])
for h in (-0.1,-0.15,-0.2):
  fF=(Pl([h,0,1])*Pl(Pw(4,1))).coef
  for d in (0.33,-0.33):
    eq=solve_equilibrium(MillerBoundary(R0,A,K,d),193,IP,0.65,B0,PolyProfiles(Pw(1,1),fF),R0=R0,a=A)
    q=eq.q_profile(x[1:]); print(h,d,f"q0={eq.q_axis():.3f}"," ".join(f"{v:.3f}" for v in q),flush=True)
