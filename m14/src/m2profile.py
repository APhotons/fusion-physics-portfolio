"""m2profile.py : smooth cylindrical profile for Module 2 from the mapped q(rho).
Fit enclosed-current function I(rho) = rho^2/q = rho^2/q0 + sum_{k=2..K} c_k rho^(2k)
(least squares, q0 fixed), so that J = (1/rho) dI/drho and J' are analytic."""
import numpy as np, json, os
from tearing import Profile
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")

def load():
    return json.load(open(os.path.join(OUT, "m2_q_rho.json")))

def fit(K=7, drop_edge=0):
    d = load()
    rho, q = np.array(d["rho"]), np.array(d["q"]); q0 = d["q0"]
    sel = slice(1, len(rho) - drop_edge)
    r, qq = rho[sel], q[sel]
    I = r ** 2 / qq - r ** 2 / q0
    A = np.vstack([r ** (2 * k) for k in range(2, K + 1)]).T
    c = np.linalg.lstsq(A, I, rcond=None)[0]
    ks = np.arange(2, K + 1)
    def Ifun(x): x = np.asarray(x, float); return x ** 2 / q0 + sum(ci * x ** (2 * k) for ci, k in zip(c, ks))
    def J(x): x = np.asarray(x, float); return 2 / q0 + sum(2 * k * ci * x ** (2 * k - 2) for ci, k in zip(c, ks))
    def dJ(x): x = np.asarray(x, float); return sum(2 * k * (2 * k - 2) * ci * x ** (2 * k - 3) for ci, k in zip(c, ks))
    def qf(x):
        x = np.asarray(x, float)
        return np.where(x < 1e-6, q0, x ** 2 / np.where(x < 1e-6, 1, Ifun(x)))
    p = Profile(qf, J, dJ, f"Module2 fit K={K}")
    resid = qf(r) - qq
    return p, dict(K=K, max_abs_q_resid=float(np.abs(resid).max()), rms_q_resid=float(np.sqrt(np.mean(resid ** 2))),
                   J_edge=float(J(1.0)), J_axis=float(J(0.0)))

if __name__ == "__main__":
    from tearing import delta_prime_extrap
    for K in [5, 6, 7, 8, 9, 10]:
        p, info = fit(K)
        out = [info]
        for (m, n) in [(2, 1), (3, 2)]:
            for b in [np.inf, 1.2, 1.0]:
                D, rs, _ = delta_prime_extrap(p, m, n, b)
                out.append((m, n, b, round(rs, 4), round(D, 3)))
        print(out)
    p, info = fit(8)
    x = np.linspace(0, 1, 11); print(np.round(p.J(x), 3)); print(np.round(p.q(x), 3))
