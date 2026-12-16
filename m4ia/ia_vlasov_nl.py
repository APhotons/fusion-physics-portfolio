"""ia_vlasov_nl.py: nonlinear 1D1V Vlasov-Poisson for electrons and ions.

A noise-free check on the ion-acoustic PIC runs. Same units and initial
condition as ia_pic2species.py: both species start with density
1 + alpha cos(kx) and Maxwellian velocities, E = 0; omega_pe = 1, Te = 1,
lambda_De = 1, ions charge +1 and mass M, Ti = Te/tau.

Method: Strang splitting. x-advection is exact (Fourier phase shift per
velocity), v-advection uses a cubic spline (scipy map_coordinates, order 3).
Poisson solve by FFT. If PIC's slow damping comes from electron trapping, this
code should show it too at alpha = 0.02, and recover the linear rate at a
tiny alpha where PIC was lost in noise.

Usage: python ia_vlasov_nl.py tau alpha T [nx nve nvi dt]
Writes data_vlasov/vl_tau<tau>_a<alpha>.npz with t, n_i mode, n_e mode, E mode.
"""
import os, sys, time
import numpy as np
from scipy.ndimage import map_coordinates


def run(tau, alpha, T, k=0.3, M=100.0, nx=64, nve=2048, nvi=1024, dt=0.25,
        vmax_e=6.0, vmax_i=8.0, every=4, nu_e=0.0):
    L = 2 * np.pi / k
    x = np.arange(nx) * L / nx
    kx = 2 * np.pi * np.fft.fftfreq(nx, L / nx)
    vti = np.sqrt(1.0 / tau / M)
    sp = []
    for name, q, m, vt, vmax, nv in (("e", -1.0, 1.0, 1.0, vmax_e, nve),
                                     ("i", 1.0, M, vti, vmax_i * vti, nvi)):
        v = np.linspace(-vmax, vmax, nv)
        dv = v[1] - v[0]
        F = np.exp(-v ** 2 / (2 * vt ** 2)) / np.sqrt(2 * np.pi * vt ** 2)
        f = (1 + alpha * np.cos(k * x))[:, None] * F[None, :]
        sp.append(dict(name=name, qm=q / m, q=q, v=v, dv=dv, f=f))

    def xadv(s, h):
        fk = np.fft.fft(s["f"], axis=0)
        fk *= np.exp(-1j * kx[:, None] * s["v"][None, :] * h)
        s["f"] = np.fft.ifft(fk, axis=0).real

    def field():
        rho = sum(s["q"] * s["f"].sum(axis=1) * s["dv"] for s in sp)
        rk = np.fft.fft(rho)
        Ek = np.zeros_like(rk)
        Ek[1:] = -1j * rk[1:] / kx[1:]
        return np.fft.ifft(Ek).real, Ek

    def vadv(s, E, h):
        # f(v) <- f(v - qm E h): shift in index units, per x row
        shift = s["qm"] * E * h / s["dv"]
        nx_, nv = s["f"].shape
        ii, jj = np.meshgrid(np.arange(nx_), np.arange(nv), indexing="ij")
        coords = np.array([ii, jj - shift[:, None]])
        s["f"] = map_coordinates(s["f"], coords, order=3, mode="constant", cval=0.0)

    nsteps = int(round(T / dt))
    ts, ni, ne, Em, WE = [], [], [], [], []
    for n in range(nsteps + 1):
        if n % every == 0:
            E, Ek = field()
            dens = [np.fft.fft(s["f"].sum(axis=1) * s["dv"]) for s in sp]
            ts.append(n * dt)
            ne.append(2 * dens[0][1] / nx)
            ni.append(2 * dens[1][1] / nx)
            Em.append(2 * Ek[1] / nx)
            WE.append(0.5 * np.sum(E ** 2) * L / nx)
        if n == nsteps:
            break
        for s in sp:
            xadv(s, 0.5 * dt)
        E, _ = field()
        for s in sp:
            vadv(s, E, dt)
        for s in sp:
            xadv(s, 0.5 * dt)
        if nu_e:  # Krook relaxation of electrons toward a local-density Maxwellian (conserves density)
            s = sp[0]
            Fm = np.exp(-s["v"] ** 2 / 2) / np.sqrt(2 * np.pi)
            n_loc = s["f"].sum(axis=1) * s["dv"]
            s["f"] += (1 - np.exp(-nu_e * dt)) * (n_loc[:, None] * Fm[None, :] - s["f"])
    return dict(t=np.array(ts), n_i=np.array(ni), n_e=np.array(ne),
                E1=np.array(Em), WE=np.array(WE))


if __name__ == "__main__":
    tau, alpha, T = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    kw = {}
    extra = []
    for a in sys.argv[4:]:
        if a.startswith("nu="):
            kw["nu_e"] = float(a[3:])
        else:
            extra.append(float(a))
    for key, val in zip(["nx", "nve", "nvi", "dt"], extra):
        kw[key] = int(val) if key != "dt" else val
    tic = time.time()
    d = run(tau, alpha, T, **kw)
    os.makedirs("data_vlasov", exist_ok=True)
    fn = f"data_vlasov/vl_tau{tau:g}_a{alpha:g}" + ("_" + "_".join(sys.argv[4:]) if sys.argv[4:] else "") + ".npz"
    np.savez_compressed(fn, **d, runtime_s=time.time() - tic, tau=tau, alpha=alpha)
    print(f"{fn} done in {time.time()-tic:.0f} s")
