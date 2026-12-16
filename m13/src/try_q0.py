"""quick q0 survey for broader FF' shapes (delta = +0.33 and -0.33, Ip 15 MA, beta_p 0.65)"""
import sys, time, json, numpy as np
from gs_solver import MillerBoundary, PolyProfiles, solve_equilibrium, diagnostics
R0,A,B0,IP,K=6.2,2.0,5.3,15e6,1.7
P=PolyProfiles.power
cases={"F(2,1)":P(2,1),"F(4,1)":P(4,1),"F(8,1)":P(8,1),"F(3,2)":P(3,2)}
for name,fF in cases.items():
  for d in (0.33,-0.33):
    t=time.time()
    eq=solve_equilibrium(MillerBoundary(R0,A,K,d),193,IP,0.65,B0,PolyProfiles(P(1,1),fF),R0=R0,a=A)
    g,_,_=diagnostics(eq)
    print(name,d,f"q0={g['q0']:.3f} q95={g['q95']:.3f} bN={g['betaN']:.2f} li3={g['li3']:.3f} t={time.time()-t:.1f}",flush=True)
