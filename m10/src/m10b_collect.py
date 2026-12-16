"""m10b_collect.py : results_v2.json = Module 10 results.json + full-orbit prompt loss + ripple."""
import os, json, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B = os.path.join(ROOT, 'out2')
res = json.load(open(os.path.join(ROOT, 'out', 'results.json')))
chk = json.load(open(f'{B}/ripple_checks.json'))
new = {'prompt_full_orbit': {}, 'ripple': {}}
for m in ('sparc', 'iter'):
    r = json.load(open(f'{B}/prompt_{m}.json')); d = np.load(f'{B}/prompt_{m}.npz')
    w = (1 - d['psiN']) ** 2; w = w / w.sum()
    diff = np.isfinite(d['t_fo']).astype(float) - np.isfinite(d['t_gc'])
    p = np.sum(w * diff); se = np.sqrt(np.sum(w ** 2 * (diff - p) ** 2))
    r['paired_fo_minus_gc_peaked'] = float(p * r['share_peaked']); r['paired_fo_minus_gc_peaked_se'] = float(se * r['share_peaked'])
    r['ratio_fo_over_gc_peaked'] = r['total_peaked_fo'] / r['total_peaked_gc']
    r['rel_stat_err_fo'] = r['total_peaked_fo_se'] / r['total_peaked_fo']
    r['innermost_birth_psiN_lost_fo'] = float(d['psiN'][np.isfinite(d['t_fo'])].min())
    r['innermost_birth_psiN_lost_gc'] = float(d['psiN'][np.isfinite(d['t_gc'])].min())
    new['prompt_full_orbit'][m] = r
    rr = json.load(open(f'{B}/ripple_{m}.json'))
    base = np.load(f'{B}/ripple_{m}_0.0.npz'); lost0 = np.isfinite(base['t'])
    onset = chk[m]['gwb']['onset']
    for k in list(rr['runs']):
        if float(k) == 0: continue
        dd = np.load(f'{B}/ripple_{m}_{k}.npz'); l = np.isfinite(dd['t'])
        extra = l & ~lost0
        ws = (1 - dd['psiN']) ** 2; ws = ws / ws.sum()
        x = l.astype(float) - lost0; pe = np.sum(ws * x); sx = np.sqrt(np.sum(ws ** 2 * (x - pe) ** 2))
        rr['runs'][k].update(
            ripple_added_peaked=float(pe), ripple_added_peaked_se=float(sx),
            n_ripple_added=int(extra.sum()), n_lost_only_without_ripple=int((lost0 & ~l).sum()),
            ripple_added_birth_psiN=sorted(np.round(dd['psiN'][extra], 3).tolist()),
            ripple_added_abs_lambda_median=float(np.median(np.abs(dd['lam'][extra]))) if extra.any() else None,
            ripple_added_loss_time_ms_median=float(np.median(dd['t'][extra]) * 1e3) if extra.any() else None,
            gwb_onset_psiN=onset[k]['psiN_onset'],
            n_added_inside_gwb_onset=int(np.sum(dd['psiN'][extra] < onset[k]['psiN_onset'])) if onset[k]['psiN_onset'] else None,
            n_sample_beyond_gwb_onset=int(np.sum(dd['psiN'] >= onset[k]['psiN_onset'])) if onset[k]['psiN_onset'] else None,
            frac_lost_beyond_gwb_onset=float(np.mean(l[dd['psiN'] >= onset[k]['psiN_onset']])) if onset[k]['psiN_onset'] else None,
            frac_lost_beyond_gwb_onset_no_ripple=float(np.mean(lost0[dd['psiN'] >= onset[k]['psiN_onset']])) if onset[k]['psiN_onset'] else None)
    new['ripple'][m] = rr
    c = {k: v for k, v in chk[m].items() if k != 'gwb'}
    c['gwb_onset'] = onset; c['R_out'] = chk[m]['gwb']['R_out']
    new['ripple'][m]['checks'] = c
new['ripple_targeted'] = {}
for m in ('sparc', 'iter'):
    rt = json.load(open(f'{B}/rippleT_{m}.json'))
    b = np.load(f'{B}/rippleT_{m}_0.0.npz'); d = np.load(f'{B}/rippleT_{m}_0.01.npz')
    l0, l = np.isfinite(b['t']), np.isfinite(d['t']); e = l & ~l0
    rt['note'] = 'births restricted to psiN >= 0.3 and |lambda| < 0.5 (trapped and barely passing); fractions are of this subset'
    rt['added_by_1pct'] = dict(n=int(e.sum()), removed=int((l0 & ~l).sum()), psiN=d['psiN'][e].round(3).tolist(),
                               lam=d['lam'][e].round(3).tolist(), t_ms=(d['t'][e] * 1e3).round(4).tolist())
    new['ripple_targeted'][m] = rt
new['ripple']['model'] = ('Phi = (F_edge*delta0/N)*(R/R_out)^N*sin(N*phi); B_rip = grad Phi: '
                          'B_R = (F_edge*delta0/R)(R/R_out)^N sin(N phi), B_phi = (F_edge*delta0/R)(R/R_out)^N cos(N phi), B_Z = 0; '
                          'N = 18, R_out = outboard-midplane LCFS radius, F_edge = R B_phi of the vacuum field')
new['ripple']['gwb_formula'] = 'delta_GWB = (eps/(pi N q))^(3/2) / (rho q\'), eps = r/R_axis, rho = m v/(Q B), q\' = dq/dr, outboard midplane'
res['module10b'] = new
json.dump(res, open(f'{B}/results_v2.json', 'w'), indent=1)
for m in ('sparc', 'iter'):
    print(m, {k: v for k, v in new['prompt_full_orbit'][m].items() if 'total' in k or 'ratio' in k or 'paired' in k or 'rel' in k or 'innermost' in k})
    for k, v in new['ripple'][m]['runs'].items():
        print(' ', k, {kk: vv for kk, vv in v.items() if kk != 'ripple_added_birth_psiN'})
        if 'ripple_added_birth_psiN' in v: print('   added births psiN', v['ripple_added_birth_psiN'])
