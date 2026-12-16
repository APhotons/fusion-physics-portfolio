#!/usr/bin/env python3
"""addendum.py : follow-up tests for Module 6.

(1) full Boris PIC diocotron at omega_c = 5 (dt halved), 10 and 20 omega_p, linear phase only,
    to see whether the m = 6 excess shrinks as omega_p / omega_c falls.
(2) upper hybrid validation with dt halved (0.05 -> 0.025) to test the energy drift.
Usage: python addendum.py dio | uh | analyse
"""
import json, os, sys, time
import numpy as np
import run_all as R

CASES = [  # (omega_c, dt): omega_c dt = 0.5 as in the original omega_c = 5 run, plus a dt check at omega_c = 5
    (5.0, 0.05), (10.0, 0.05), (20.0, 0.025)]
TMAX_WD = 22.0


def tag(wc, dt):
    return f"_wc{wc:g}_dt{dt:g}"


def run_dio():
    for wc, dt in CASES:
        p = dict(R.DIO, wc_pic=wc, dt_pic=dt, tmax_pic_wD=TMAX_WD, snap_wD=(0.0,))
        t0 = time.time()
        R.run_diocotron("pic", p=p, tag=tag(wc, dt))
        print("done", wc, dt, time.time() - t0, flush=True)


def run_uh():
    out = {}
    for wc in (0.5, 1.0, 2.0):
        for dt in (0.025,):
            t0 = time.time()
            g, h, sig = R.run_cold_oscillation(wc, dt=dt)
            a = R.analyse_cold(g, h, sig, wc, dt)
            a["runtime_s"] = R.r(time.time() - t0, 1)
            a["dt"] = dt
            np.savez(os.path.join(R.DATA, f"val_uh_{wc}_dt{dt}.npz"), t=h["t"], TE=h["TE"], KE=h["KE"], FE=h["FE"])
            out[f"wc_{wc}_dt_{dt}"] = a
            print("uh", wc, dt, a["energy"], flush=True)
    json.dump(out, open(os.path.join(R.DATA, "uh_dt_half.json"), "w"), indent=1)


def run_uh_probe():
    """omega_c = 1 only: which knob changes the drift (particles per cell, cell size, amplitude)?"""
    out = {}
    for name, kw in (("ppc64", dict(pside=8)), ("dx0.5", dict(nx=128)), ("eps0.005", dict(eps=0.005))):
        t0 = time.time()
        g, h, sig = R.run_cold_oscillation(1.0, **kw)
        te = h["TE"]
        out[name] = {"settings": {k: v for k, v in kw.items()},
                     "max_rel_change_total_energy": R.r(np.max(np.abs(te - te[0])) / te[0], 7),
                     "end_rel_change_total_energy": R.r(te[-1] / te[0] - 1, 7),
                     "runtime_s": R.r(time.time() - t0, 1)}
        print(name, out[name], flush=True)
    json.dump(out, open(os.path.join(R.DATA, "uh_probe.json"), "w"), indent=1)


def analyse():
    res = R.load_results()
    p = R.DIO
    A_ = {}
    rows = {}
    base = res["study_diocotron"]["pic"]["modes"]
    rows["wc5_dt0.1_original"] = {"omega_c": 5.0, "dt": 0.1, "omega_c_dt": 0.5,
                                  "omegap_over_omegac_sq": 0.04,
                                  "modes": {m: {"gamma_two_root_fit": base[m]["gamma_two_root_fit"],
                                                "two_root_rel_error_pct": base[m]["two_root_rel_error_pct"]}
                                            for m in ("3", "4", "5", "6")}}
    gcm = res["study_diocotron"]["gc"]["modes"]
    for wc, dt in CASES:
        d = np.load(os.path.join(R.DATA, f"dio_pic{tag(wc, dt)}.npz"))
        t = d["t"] * float(d["wD"])
        A = d["amps"]
        iend = int(np.argmax(A[:, :8].max(axis=1) > R.LIN_THRESH * p["a"]))
        mm = {}
        for m in range(3, 7):
            k = 2 * np.pi * m / p["Lx"]
            gth = R.diocotron_gamma(k, p["a"], Ly=p["Ly"])
            g3, e3 = R.fit_growth_two_root(t[:iend], A[:iend, m - 1], gth)
            mm[str(m)] = {"gamma_two_root_fit": R.r(g3, 5), "gamma_two_root_fit_stat_err": R.r(e3, 6),
                          "two_root_rel_error_pct": R.r(100 * (g3 / gth - 1), 2),
                          "diff_vs_guiding_center_pct": R.r(100 * (g3 / gcm[str(m)]["gamma_two_root_fit"] - 1), 2)}
        te = d["TE"]
        rows[f"wc{wc:g}_dt{dt:g}"] = {"omega_c": wc, "dt": dt, "omega_c_dt": R.r(wc * dt, 3),
                                      "omegap_over_omegac_sq": R.r(1 / wc ** 2, 5),
                                      "dt_times_omegaD": R.r(dt / wc, 6),
                                      "fit_t_end_omegaD": R.r(t[iend], 2), "t_end_omegaD": R.r(t[-1], 2),
                                      "runtime_s": R.r(float(d["runtime"]), 1),
                                      "max_rel_change_total_energy": R.r(np.max(np.abs(te - te[0])) / te[0], 7),
                                      "modes": mm}
    for m in ("3", "4", "5", "6"):
        rows["wc5_dt0.1_original"]["modes"][m]["diff_vs_guiding_center_pct"] = R.r(
            100 * (base[m]["gamma_two_root_fit"] / gcm[m]["gamma_two_root_fit"] - 1), 2)
    uh = json.load(open(os.path.join(R.DATA, "uh_dt_half.json")))
    uhs = {}
    for k, a in uh.items():
        wc = a["B0z_equals_omega_c"]
        old = res["validation_upper_hybrid"][f"wc_{wc}"]
        uhs[k] = {"omega_c": wc, "dt": a["dt"],
                  "max_rel_change_total_energy": a["energy"]["max_rel_change_total_energy"],
                  "max_rel_change_total_energy_dt0.05": old["energy"]["max_rel_change_total_energy"],
                  "end_rel_change_total_energy": None,
                  "omega_fit": {m: a["modes"][m]["omega_fit"] for m in a["modes"]},
                  "rel_error_vs_continuum_pct": {m: a["modes"][m]["rel_error_vs_continuum_pct"] for m in a["modes"]},
                  "rel_error_vs_grid_theory_pct": {m: a["modes"][m]["rel_error_vs_grid_theory_pct"] for m in a["modes"]},
                  "runtime_s": a["runtime_s"]}
        dd = np.load(os.path.join(R.DATA, f"val_uh_{wc}_dt{a['dt']}.npz"))
        uhs[k]["end_rel_change_total_energy"] = R.r(dd["TE"][-1] / dd["TE"][0] - 1, 7)
        do = np.load(os.path.join(R.DATA, f"val_uh_{wc}.npz"))
        uhs[k]["end_rel_change_total_energy_dt0.05"] = R.r(do["TE"][-1] / do["TE"][0] - 1, 7)
    pr = os.path.join(R.DATA, "uh_probe.json")
    probe = json.load(open(pr)) if os.path.exists(pr) else {}
    res["addendum"] = {"diocotron_field_scan": rows, "upper_hybrid_dt_half": uhs,
                       "upper_hybrid_drift_probe_wc1": probe,
                       "note": "fit method identical to study_diocotron two-root fit; runs stop at t omega_D = 22"}
    R.save_results(res)
    fig(res)
    print(json.dumps(res["addendum"], indent=1))


def fig(res):
    plt = R.style()
    C = R.C
    rows = res["addendum"]["diocotron_field_scan"]
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4))
    order = [("wc5_dt0.1_original", "o"), ("wc5_dt0.05", "s"), ("wc10_dt0.05", "^"), ("wc20_dt0.025", "D")]
    cols = [C["blue"], C["orange"], C["aqua"], C["magenta"]]
    for j, m in enumerate(("3", "4", "5", "6")):
        xs, ys = [], []
        for key, mk in order:
            rw = rows[key]
            xs.append(rw["omegap_over_omegac_sq"] + (0.0006 if key == "wc5_dt0.05" else 0))
            ys.append(rw["modes"][m]["diff_vs_guiding_center_pct"])
        ax[0].plot(xs, ys, "-", color=cols[j], lw=1, alpha=0.6)
        for (key, mk), x, y in zip(order, xs, ys):
            ax[0].plot(x, y, mk, ms=7, color=cols[j], mec="white", mew=1,
                       label=f"m = {m}" if key == "wc20_dt0.025" else None)
    ax[0].axhline(0, color=C["ink2"], lw=0.8)
    ax[0].set_xlabel("(omega_p / omega_c)^2   (0 = guiding-center limit)")
    ax[0].set_ylabel("full PIC gamma minus guiding-center gamma  (%)")
    ax[0].set_xlim(-0.002, 0.044)
    ax[0].set_title("(a) full PIC diocotron vs field strength")
    ax[0].legend(fontsize=8, title="o: wc=5 dt=0.1, s: wc=5 dt=0.05,\n^: wc=10, D: wc=20", title_fontsize=7.5)
    uh = res["addendum"]["upper_hybrid_dt_half"]
    for wc, c in zip((0.5, 1.0, 2.0), cols):
        do = np.load(os.path.join(R.DATA, f"val_uh_{wc}.npz"))
        dn = np.load(os.path.join(R.DATA, f"val_uh_{wc}_dt0.025.npz"))
        ax[1].plot(do["t"], 100 * (do["TE"] / do["TE"][0] - 1), color=c, lw=1.2, label=f"omega_c = {wc}, dt = 0.05")
        ax[1].plot(dn["t"], 100 * (dn["TE"] / dn["TE"][0] - 1), "--", color=c, lw=1.2, label=f"omega_c = {wc}, dt = 0.025")
    ax[1].set_xlabel("time  t omega_p")
    ax[1].set_ylabel("total energy change  (%)")
    ax[1].set_title("(b) upper hybrid runs: energy with dt halved")
    ax[1].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(R.HERE, "addendum_field_scan_and_dt.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    {"dio": run_dio, "uh": run_uh, "uh_probe": run_uh_probe, "analyse": analyse}[sys.argv[1]]()
