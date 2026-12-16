"""Multiple-time-origin estimator: 0.5 d/dtau <dA dB>, dA = A(t0+tau) - A(t0), averaged over
origins t0 >= t_skip and particles; slope fitted over lags [tau1, tau2]. Bootstrap over particles."""
import numpy as np


def msd_curve(t, A, B, t_skip, lags):
    """A, B: (S, N). Returns per-particle mean product of increments for each lag index (L, N)."""
    i0 = np.searchsorted(t, t_skip)
    out = []
    for L in lags:
        dA = A[i0 + L:] - A[i0:len(t) - L]
        dB = B[i0 + L:] - B[i0:len(t) - L]
        out.append((dA * dB).mean(0))
    return np.array(out)


def fit(t, A, B, t_skip, tau1, tau2, nboot=200, seed=1):
    dts = t[1] - t[0]
    lags = np.arange(max(1, int(round(tau1 / dts))), int(round(tau2 / dts)) + 1)
    P = msd_curve(t, A, B, t_skip, lags)          # (L, N)
    tau = lags * dts

    def slope(idx):
        y = P[:, idx].mean(1)
        return 0.5 * np.polyfit(tau, y, 1)[0]
    N = A.shape[1]
    val = slope(np.arange(N))
    rng = np.random.default_rng(seed)
    bs = [slope(rng.integers(0, N, N)) for _ in range(nboot)]
    return float(val), float(np.std(bs))
