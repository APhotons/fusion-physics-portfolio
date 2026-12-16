"""slow.py : follow NBI-born deuterons with the Module 3 guiding-center equations (orbits.gc_rhs,
RK4) in the Module 2 equilibrium, with Stix (1972) drag on electrons and ions applied by operator
splitting after every orbit step (exact drag solution at the local n_e, T_e; nbi.drag_step).

Drag acceleration: each marker i has its drag rates multiplied by K_i, chosen so that its analytic
slowing time at the birth point equals N_TR toroidal-transit times L/v0 (L = 2 pi R0 q_ref, fixed).
Physical time = simulated time * K_i. Valid while slowing stays slow compared with orbit periods
(checked by repeating a subset at half the number of transits). No pitch-angle scattering.

Loss: guiding center reaches psiN >= 1 (last closed flux surface treated as the wall).
Thermalized: E <= 1.5 T_i(local), T_i = T_e; the remaining energy is booked as 'thermalized residual'.
"""
from pathlib import Path as _PortfolioPath
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, str(_PortfolioPath(__file__).resolve().parents[2] / 'm3shaped/src'))
from field import ShapedField
from orbits import gc_rhs
from nbi import ne_of, Te_of, tau_s, E_crit, drag_step, stix_ion_fraction, stix_time, M_D, E_CH, KEV

OUT = os.path.join(os.path.dirname(HERE), "out")
L_TRANSIT = 2 * np.pi * 6.2 * 2.0     # m, reference connection length (q_ref = 2)
NB = 40


def energy(f, R, Z, vpar, mu):
    return 0.5 * M_D * vpar ** 2 + mu * f.Bmag(R, Z)


def follow(f, R, phi, Z, vpar, mu, E0_keV, n_tr=100, step_m=0.3, flat=None, max_factor=4.0,
           traj_idx=(), traj_every=20, K_override=None, log=None):
    """flat = (ne, Te_keV) uses uniform plasma parameters (validation). Returns dict."""
    m, Q = M_D, E_CH
    N = R.size
    R, phi, Z, vpar, mu = (np.array(a, float) for a in (R, phi, Z, vpar, mu))
    v0 = np.sqrt(2 * E0_keV * KEV / m)
    dt = step_m / v0

    def plasma(Rr, Zz):
        if flat is not None:
            return np.full(Rr.shape, flat[0]), np.full(Rr.shape, flat[1]), np.zeros(Rr.shape)
        p = f.psiN(Rr, Zz)
        return ne_of(p), Te_of(p), p

    ne, Te, p0 = plasma(R, Z)
    ts0, Ec0 = tau_s(ne, Te), E_crit(Te)
    t_an = stix_time(E0_keV / Ec0, ts0, 1.5 * Te / Ec0)
    fi_an = stix_ion_fraction(E0_keV / Ec0, 1.5 * Te / Ec0)
    K = t_an / (n_tr * L_TRANSIT / v0) if K_override is None else np.full(N, float(K_override))
    E0 = np.full(N, E0_keV * KEV)
    We, Wi, Wres, Wlost, dnum = (np.zeros(N) for _ in range(5))
    t_end = np.full(N, np.nan)
    status = np.zeros(N, int)          # 0 active, 1 thermalized, 2 lost
    E_at_loss = np.full(N, np.nan)
    pe_prof, pi_prof = np.zeros(NB), np.zeros(NB)
    traj = {int(i): [] for i in traj_idx}
    nmax = int(max_factor * n_tr * L_TRANSIT / step_m) + 1
    act = np.arange(N)
    Ecur = energy(f, R, Z, vpar, mu)
    t0 = time.time()
    for n in range(nmax):
        if act.size == 0:
            break
        Ra, Za, va, ma = R[act], Z[act], vpar[act], mu[act]
        Eb = Ecur[act]
        h = dt
        k1 = gc_rhs(f, Ra, Za, va, ma, m, Q)
        k2 = gc_rhs(f, Ra + .5 * h * k1[0], Za + .5 * h * k1[2], va + .5 * h * k1[3], ma, m, Q)
        k3 = gc_rhs(f, Ra + .5 * h * k2[0], Za + .5 * h * k2[2], va + .5 * h * k2[3], ma, m, Q)
        k4 = gc_rhs(f, Ra + h * k3[0], Za + h * k3[2], va + h * k3[3], ma, m, Q)
        w = h / 6
        Ra = Ra + w * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        phi[act] += w * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        Za = Za + w * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        va = va + w * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        Ea = energy(f, Ra, Za, va, ma)
        bad = ~np.isfinite(Ea)
        Ea = np.where(bad, Eb, Ea)
        dnum[act] += Ea - Eb
        ne, Te, p = plasma(Ra, Za)
        lost = bad | ((p >= 1.0) if flat is None else np.zeros(act.size, bool))
        # drag on the survivors
        sv = ~lost
        E1 = Ea.copy()
        if sv.any():
            ts_, Ec_ = tau_s(ne[sv], Te[sv]), E_crit(Te[sv]) * KEV
            E1s, dWe, dWi = drag_step(Ea[sv], Ec_, ts_, h * K[act][sv])
            E1[sv] = E1s
            ia = act[sv]
            We[ia] += dWe
            Wi[ia] += dWi
            if flat is None:
                b = np.clip((p[sv] * NB).astype(int), 0, NB - 1)
                pe_prof += np.bincount(b, dWe, NB)
                pi_prof += np.bincount(b, dWi, NB)
            sc = np.sqrt(E1s / Ea[sv])
            va[sv] *= sc
            ma = ma.copy()
            ma[sv] *= sc ** 2
        R[act], Z[act], vpar[act], mu[act] = Ra, Za, va, ma
        Ecur[act] = E1
        tphys = (n + 1) * dt * K[act]
        therm = sv & (E1 <= 1.5 * Te * KEV)
        il = act[lost]
        status[il], Wlost[il], E_at_loss[il], t_end[il] = 2, Ea[lost], Ea[lost], tphys[lost]
        it = act[therm]
        status[it], Wres[it], t_end[it] = 1, E1[therm], tphys[therm]
        if n % traj_every == 0:
            for i in traj:
                pos = np.searchsorted(act, i)
                if pos < act.size and act[pos] == i:
                    traj[i].append((tphys[pos], R[i], Z[i], Ecur[i] / KEV))
        act = act[status[act] == 0]
        if log and n % 2000 == 0:
            print(f"  step {n}/{nmax} active {act.size} lost {np.sum(status == 2)} wall {time.time() - t0:.0f}s",
                  file=log, flush=True)
    # anything still active: book remaining energy as residual
    Wres[act] = Ecur[act]
    closure = (We + Wi + Wres + Wlost - dnum) / E0 - 1.0
    return dict(We=We, Wi=Wi, Wres=Wres, Wlost=Wlost, dnum=dnum, E0=E0, status=status, t_end=t_end, K=K,
                E_at_loss=E_at_loss, t_an=t_an, fi_an=fi_an, psiN_gc0=p0, pe_prof=pe_prof, pi_prof=pi_prof,
                closure=closure, n_unfinished=int(act.size), steps=n + 1, dt_sim=dt,
                traj={i: np.array(v) for i, v in traj.items()}, runtime_s=time.time() - t0)


def summarize(r, weight):
    s = r["status"]
    E0 = r["E0"]
    Wsum = np.sum(E0)
    fin = s == 1
    out = dict(
        n_markers=int(s.size), n_thermalized=int(np.sum(fin)), n_lost=int(np.sum(s == 2)),
        n_unfinished=r["n_unfinished"],
        lost_number_frac=float(np.mean(s == 2)),
        lost_energy_frac=float(np.sum(r["Wlost"]) / Wsum),
        prompt_lost_number_frac=float(np.mean((s == 2) & (r["E_at_loss"] > 0.95 * E0))),
        frac_to_electrons=float(np.sum(r["We"]) / Wsum), frac_to_ions=float(np.sum(r["Wi"]) / Wsum),
        frac_thermalized_residual=float(np.sum(r["Wres"]) / Wsum),
        ion_share_of_collisional=float(np.sum(r["Wi"]) / np.sum(r["We"] + r["Wi"])),
        ion_share_analytic_birthpoint=float(np.mean(r["fi_an"][fin]) if fin.any() else np.nan),
        ion_frac_sim_thermalized_only=float(np.mean((r["Wi"] / E0)[fin]) if fin.any() else np.nan),
        t_slow_mean_s=float(np.nanmean(r["t_end"][fin])), t_slow_median_s=float(np.nanmedian(r["t_end"][fin])),
        t_slow_analytic_birth_mean_s=float(np.mean(r["t_an"][fin])),
        energy_closure_max_abs=float(np.max(np.abs(r["closure"]))),
        numerical_energy_drift_frac=float(np.sum(r["dnum"]) / Wsum),
        K_min=float(r["K"].min()), K_max=float(r["K"].max()), steps=int(r["steps"]), runtime_s=r["runtime_s"])
    return out


def run_energy(Eb, n_tr=100, sub=None, tag="", birth=""):
    f = ShapedField(os.path.join(OUT, "eq_pos.npz"))
    d = np.load(os.path.join(OUT, f"birth_{int(Eb)}keV{birth}.npz"))
    idx = np.arange(d["R"].size) if sub is None else np.arange(0, d["R"].size, sub)
    order = np.argsort(d["psiN_birth"][idx])
    tr = tuple(int(idx[order[k]]) for k in np.linspace(0, idx.size - 1, 4).astype(int)) if sub is None else ()
    trl = tuple(np.searchsorted(idx, i) for i in tr)
    log = open(os.path.join(OUT, f"log_slow_{int(Eb)}{tag}.txt"), "w")
    r = follow(f, d["R"][idx], d["phi"][idx], d["Z"][idx], d["vpar"][idx], d["mu"][idx], Eb,
               n_tr=n_tr, traj_idx=trl, log=log)
    s = summarize(r, d["weight"][idx])
    s.update(E_keV=Eb, n_tr=n_tr)
    print(Eb, tag, json.dumps(s), file=log, flush=True)
    json.dump(s, open(os.path.join(OUT, f"slow_{int(Eb)}keV{tag}.json"), "w"), indent=1)
    np.savez(os.path.join(OUT, f"slow_{int(Eb)}keV{tag}.npz"),
             **{k: r[k] for k in ("We", "Wi", "Wres", "Wlost", "dnum", "E0", "status", "t_end", "K", "E_at_loss",
                                  "t_an", "fi_an", "psiN_gc0", "pe_prof", "pi_prof", "closure")},
             psiN_birth=d["psiN_birth"][idx],
             **{f"traj_{j}": v for j, v in r["traj"].items()})
    return s


if __name__ == "__main__":
    Eb = float(sys.argv[1])
    n_tr = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    sub = int(sys.argv[3]) if len(sys.argv) > 3 else None
    tag = sys.argv[4] if len(sys.argv) > 4 else ""
    birth = sys.argv[5] if len(sys.argv) > 5 else ""
    print(run_energy(Eb, n_tr, sub, tag, birth))
