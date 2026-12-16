"""Independent check of the s-alpha marginal alpha by a different method: second-order finite
differences of -(G F')' - alpha Q F = lam W F on [0, L] (even mode: F'(0)=0, F(L)=0),
weight W = 1 + P^2 (so lam ~ normalised omega^2 sign). Marginal alpha where the lowest lam = 0.
Dirichlet at finite L over-stabilises, so alpha_c(L) approaches the true value from above."""
import numpy as np, json, sys
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
def lam_min(s, a, L, h=0.02):
    """full domain [-L, L], F(+-L) = 0, symmetric tridiagonal, lowest eigenvalue"""
    from scipy.linalg import eigh_tridiagonal
    n = int(round(2 * L / h)); th = -L + h * np.arange(1, n)        # interior nodes
    thh = -L + h * (np.arange(n) + 0.5)                             # half points
    G = 1 + (s * thh - a * np.sin(thh)) ** 2
    Q = a * (np.cos(th) + np.sin(th) * (s * th - a * np.sin(th)))
    main = (G[:-1] + G[1:]) / h**2 - Q
    off = -G[1:-1] / h**2
    return eigh_tridiagonal(main, off, select="i", select_range=(0, 0))[0][0]
res = {}
for s in (0.5, 1.0, 2.0):
    for L in (10*np.pi, 20*np.pi, 40*np.pi):
        ac = brentq(lambda a: lam_min(s, a, L), 0.05, {0.5: 1.0, 1.0: 1.2, 2.0: 2.0}[s], xtol=1e-4)
        res[f"s{s}_L{L/np.pi:.0f}pi"] = ac; print(s, f"L={L/np.pi:.0f}pi", f"alpha_c={ac:.4f}", flush=True)
json.dump(res, open("../out/check_fd.json", "w"), indent=1)
