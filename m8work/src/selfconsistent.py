"""
selfconsistent.py : Module 8 follow-up. Feed the Sauter bootstrap current back into the
Module 2 Grad-Shafranov solve.

Author: Manav S. Thompson (fusion physics portfolio, Module 8)

Current model (Ip fixed at 15 MA, betap fixed):
    J_phi = a_p R fp(psiN)                      pressure-driven part (Module 2, unchanged)
          + c_F fF(psiN) / R                   driven / ohmic part, original Module 2 shape, scaled
          + FFbs(psiN) / (mu0 R)              bootstrap part
with FFbs = mu0 F <j_bs.B> / <B^2>, i.e. the bootstrap current is a parallel current K B with
K = <j_bs.B>/<B^2>, whose toroidal component is K F / R. a_p is set by betap and c_F by Ip,
exactly as in Module 2. F^2(psiN) = F_b^2 + 2 psi_ax int_psiN^1 FF'(s) ds.

Outer loop: solve GS with FFbs frozen (Picard to 1e-10, warm start), recompute surfaces and
j_bs, update FFbs with under-relaxation, stop when f_bs changes by < tol between outer steps.
Reuses GSOperator, quad_axis, extend_psi, SplinePsi, Equilibrium, diagnostics from gs_solver.py.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid

from gs_solver import (GSOperator, quad_axis, extend_psi, SplinePsi, Equilibrium, MU0)
import bootstrap as bs


class Table:
    """Piecewise-linear function of psiN on [0, 1] with its tail integral int_x^1."""

    def __init__(self, x, y, edge="zero"):
        xx = np.r_[0.0, x, 1.0]
        # edge="zero": bootstrap -> 0 at psiN = 1 (Module 2 profile, p' -> 0 there);
        # edge="extrap": linear extrapolation from the last two surfaces (pedestal case)
        ye = 0.0 if edge == "zero" else y[-1] + (y[-1] - y[-2]) * (1.0 - x[-1]) / (x[-1] - x[-2])
        yy = np.r_[y[0], y, ye]
        self.xx, self.yy = xx, yy
        cum = cumulative_trapezoid(yy, xx, initial=0.0)
        self.tail = cum[-1] - cum

    def __call__(self, x):
        return np.interp(x, self.xx, self.yy)

    def G(self, x):
        return np.interp(x, self.xx, self.tail)


def solve_with_bs(boundary, nR, Ip, betap, B0, profiles, R0, a, FFbs, op=None, psi0=None,
                  relax=0.5, tol=1e-10, maxit=500):
    """Module 2 Picard loop with an extra fixed bootstrap FF' term (FFbs: Table in psiN)."""
    op = op or GSOperator(boundary, nR)
    g = op.grid
    m = op.wmask
    Rw, w = g.RR[m], op.w[m]
    Rin = op.Rin
    vol = np.sum(2 * np.pi * Rw * w)
    Lp = boundary.perimeter()
    Bpbar = MU0 * Ip / Lp
    area = w.sum()
    psi = psi0 if psi0 is not None else op.solve(-MU0 * Rin * np.full(op.n, Ip / area))
    for it in range(1, maxit + 1):
        psi_ax, _, _ = quad_axis(psi, op.inside, g.R, g.Z)
        xw = np.clip(1.0 - psi[m] / psi_ax, 0.0, 1.0)
        P1 = np.sum(2 * np.pi * Rw * w * psi_ax * profiles.Gp(xw))
        a_p = betap * Bpbar ** 2 * vol / (2 * MU0 * P1)
        Ip1 = np.sum(w * Rw * profiles.fp(xw))
        IF1 = np.sum(w * profiles.fF(xw) / Rw)
        Ibs = np.sum(w * FFbs(xw) / (MU0 * Rw))
        c_F = (Ip - a_p * Ip1 - Ibs) / IF1
        xin = np.clip(1.0 - psi[op.inside] / psi_ax, 0.0, 1.0)
        J = a_p * Rin * profiles.fp(xin) + c_F * profiles.fF(xin) / Rin + FFbs(xin) / (MU0 * Rin)
        psi_new = op.solve(-MU0 * Rin * J)
        change = np.max(np.abs(psi_new - psi)) / abs(psi_ax)
        psi = relax * psi_new + (1 - relax) * psi
        if change < tol:
            break
    psi_ax, _, _ = quad_axis(psi, op.inside, g.R, g.Z)
    F_b = R0 * B0

    def p_func(x, a_p=a_p, psi_ax=psi_ax):
        return a_p * psi_ax * profiles.Gp(np.asarray(x))

    def F_func(x, c_F=c_F, psi_ax=psi_ax):
        x = np.asarray(x)
        return np.sqrt(F_b ** 2 + 2 * MU0 * c_F * psi_ax * profiles.GF(x) + 2 * psi_ax * FFbs.G(x))

    def J_func(R, x, a_p=a_p, c_F=c_F):
        return a_p * R * profiles.fp(x) + c_F * profiles.fF(x) / R + FFbs(x) / (MU0 * R)

    psi_full = extend_psi(op, psi)
    eq = Equilibrium(op, psi_full, SplinePsi(g.R, g.Z, psi_full), psi_ax, p_func, F_func, J_func,
                     Ip, B0, R0, a, meta=dict(iterations=it, final_change=change, a_p=a_p, c_F=c_F,
                                              profiles=profiles, I_bs_grid=Ibs))
    return eq, op, psi


def jB_total(eq, sq, FFbs):
    """Equilibrium <j.B> = F p' + (FF'/F) <B^2>/mu0 with the full FF' (driven + bootstrap)."""
    prof = eq.meta["profiles"]
    x = sq["x"]
    FFp = MU0 * eq.meta["c_F"] * prof.fF(x) + FFbs(x)
    return sq["F"] * eq.meta["a_p"] * prof.fp(x) + FFp / sq["F"] * sq["B2avg"] / MU0


def self_consistent(boundary, nR, Ip, betap, B0, profiles, R0, a, xs, tol_fbs=1e-3, tol_stop=1e-6,
                    relax=0.7, max_outer=40, density="base: n = n0 (1 - 0.3 psiN^2)", log=print,
                    bs_func=None, edge="zero", nR_op=None, cancel_pprime=False):
    """cancel_pprime=True (pedestal runs): the table FF'_tab = mu0 F (<j_bs.B> - F p') / <B^2> also
    removes the parallel current that the F p' term would otherwise put into the pedestal, so that
    <j.B> = <j_bs.B> + (smooth driven part c_F fF <B^2>/F). This is the usual parallel-current
    constraint; without it a fixed smooth FF' shape leaves a large unphysical parallel current spike
    wherever p' is large."""
    """Outer iteration. Continues past tol_fbs down to tol_stop so the convergence is visible.
    Returns final eq, sq, bootstrap dict, history."""
    FFbs = Table(xs, np.zeros_like(xs), edge)
    op = psi = None
    hist = []
    f_prev = None
    n_at_tol = None
    for k in range(max_outer):
        eq, op, psi = solve_with_bs(boundary, nR, Ip, betap, B0, profiles, R0, a, FFbs, op=op, psi0=psi)
        sq = bs.surface_quantities(eq, xs)
        b = bs.bootstrap_profile(eq, sq, density=density) if bs_func is None else bs_func(eq, sq)
        dI = bs.toroidal_current_from_jB(b["jB_bs"], sq)
        I_bs = float(np.sum(dI) / xs.size)
        f = I_bs / Ip
        pp = eq.meta["a_p"] * eq.meta["profiles"].fp(xs)
        if cancel_pprime:
            new = MU0 * sq["F"] * (b["jB_bs"] - sq["F"] * pp) / sq["B2avg"]
            jB_carried = FFbs(xs) * sq["B2avg"] / (MU0 * sq["F"]) + sq["F"] * pp
        else:
            new = MU0 * sq["F"] * b["jB_bs"] / sq["B2avg"]
            jB_carried = FFbs(xs) * sq["B2avg"] / (MU0 * sq["F"])
        # bootstrap actually carried by the solved equilibrium (what the GS solve used)
        f_in = float(np.sum(bs.toroidal_current_from_jB(jB_carried, sq)) / xs.size) / Ip
        df = abs(f - f_prev) if f_prev is not None else np.nan
        tchg = float(np.max(np.abs(new - FFbs(xs))) / max(np.max(np.abs(new)), 1e-300))
        hist.append(dict(outer=k, f_bs_computed=f, f_bs_in_equilibrium=f_in, delta_f_bs=df, table_rel_change=tchg,
                         q0=float(eq.q_axis()), inner_picard_iterations=int(eq.meta["iterations"])))
        log(f"    outer {k:2d}: f_bs={f:.6f} (in eq {f_in:.6f}) df={df:.2e} q0={hist[-1]['q0']:.4f} "
            f"inner its={eq.meta['iterations']}")
        if n_at_tol is None and k > 0 and df < tol_fbs:
            n_at_tol = k
        if k > 0 and df < tol_stop and (not cancel_pprime or tchg < 1e-4):
            break
        f_prev = f
        FFbs = Table(xs, relax * new + (1 - relax) * FFbs(xs), edge)
    return eq, sq, b, FFbs, hist, n_at_tol
