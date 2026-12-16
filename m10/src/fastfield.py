"""fastfield.py : numba kernels for Module 10 ripple extension (full-orbit prompt loss and toroidal-field ripple).

Field = axisymmetric equilibrium (bicubic B-spline of psi, cubic spline of F(psiN), exactly the
ShapedField of field.py) + a vacuum ripple field built from a scalar potential:

    Phi_rip(R, phi, Z) = (F_edge * delta0 / N) * (R / R_out)^N * sin(N phi)
    B_rip = grad Phi_rip:
        B_R   = (F_edge * delta0 / R) * (R / R_out)^N * sin(N phi)
        B_phi = (F_edge * delta0 / R) * (R / R_out)^N * cos(N phi)
        B_Z   = 0

(R/R_out)^N sin(N phi) is an exact solution of Laplace's equation, so div B_rip = 0 and
curl B_rip = 0 exactly. With B_phi,eq = F/R the toroidal field is (F_edge/R)(1 + delta(R) cos N phi)
where delta(R) = delta0 (R/R_out)^N, the usual ripple amplitude (Bmax - Bmin)/(Bmax + Bmin).
R_out = outboard-midplane major radius of the LCFS, so delta = delta0 there.

Kernels:
  fo_run   : Boris full orbits, one thread per particle, stop at first LCFS crossing.
  gc_run   : guiding-center (drift-kinetic, B* form) RK4 in the 3D field, stop at LCFS crossing.
"""
import numpy as np
from numba import njit, prange

P = 3  # spline degree


@njit(cache=True)
def _span(t, nb, x):
    # nb = number of basis functions; valid span in [P, nb-1]
    if x <= t[P]:
        return P
    if x >= t[nb]:
        return nb - 1
    lo, hi = P, nb
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if x >= t[mid]:
            lo = mid
        else:
            hi = mid
    return lo


@njit(cache=True)
def _basis_ders(t, i, x, ders, ndu, left, right, a):
    """Piegl-Tiller A2.3: ders[k, j] = k-th derivative of N_{i-3+j,3}(x), k = 0..2."""
    ndu[0, 0] = 1.0
    for j in range(1, P + 1):
        left[j] = x - t[i + 1 - j]
        right[j] = t[i + j] - x
        saved = 0.0
        for r in range(j):
            ndu[j, r] = right[r + 1] + left[j - r]
            temp = ndu[r, j - 1] / ndu[j, r]
            ndu[r, j] = saved + right[r + 1] * temp
            saved = left[j - r] * temp
        ndu[j, j] = saved
    for j in range(P + 1):
        ders[0, j] = ndu[j, P]
    for r in range(P + 1):
        s1, s2 = 0, 1
        a[0, 0] = 1.0
        for k in range(1, 3):
            d = 0.0
            rk = r - k; pk = P - k
            if r >= k:
                a[s2, 0] = a[s1, 0] / ndu[pk + 1, rk]
                d = a[s2, 0] * ndu[rk, pk]
            j1 = 1 if rk >= -1 else -rk
            j2 = k - 1 if r - 1 <= pk else P - r
            for j in range(j1, j2 + 1):
                a[s2, j] = (a[s1, j] - a[s1, j - 1]) / ndu[pk + 1, rk + j]
                d += a[s2, j] * ndu[rk + j, pk]
            if r <= pk:
                a[s2, k] = -a[s1, k - 1] / ndu[pk + 1, r]
                d += a[s2, k] * ndu[r, pk]
            ders[k, r] = d
            s1, s2 = s2, s1
    rr = P
    for k in range(1, 3):
        for j in range(P + 1):
            ders[k, j] *= rr
        rr *= (P - k)


@njit(cache=True)
def psi_derivs(tx, ty, c, nby, R, Z, out, ws):
    """out = psi, psi_R, psi_Z, psi_RR, psi_RZ, psi_ZZ. ws = scratch from scratch()."""
    nbx = tx.size - P - 1
    ix = _span(tx, nbx, R); iz = _span(ty, nby, Z)
    dx, dz, ndu, left, right, a = ws[0], ws[1], ws[2], ws[3], ws[4], ws[5]
    _basis_ders(tx, ix, R, dx, ndu, left, right, a); _basis_ders(ty, iz, Z, dz, ndu, left, right, a)
    for q in range(6):
        out[q] = 0.0
    for a in range(4):
        row = (ix - P + a) * nby
        for b in range(4):
            cc = c[row + iz - P + b]
            out[0] += cc * dx[0, a] * dz[0, b]
            out[1] += cc * dx[1, a] * dz[0, b]
            out[2] += cc * dx[0, a] * dz[1, b]
            out[3] += cc * dx[2, a] * dz[0, b]
            out[4] += cc * dx[1, a] * dz[1, b]
            out[5] += cc * dx[0, a] * dz[2, b]


@njit(cache=True)
def F_eval(xk, ck, psi, psi_axis):
    """F and dF/dpsi (CubicSpline in psiN, held constant outside [0, 1])."""
    x = 1.0 - psi / psi_axis
    inside = (x > 0.0) and (x < 1.0)
    xc = min(max(x, xk[0]), xk[-1])
    n = xk.size - 1
    lo, hi = 0, n
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xc >= xk[mid]:
            lo = mid
        else:
            hi = mid
    h = xc - xk[lo]
    F = ((ck[0, lo] * h + ck[1, lo]) * h + ck[2, lo]) * h + ck[3, lo]
    dF = (3 * ck[0, lo] * h + 2 * ck[1, lo]) * h + ck[2, lo]
    if not inside:
        dF = 0.0
    return F, -dF / psi_axis


@njit(cache=True)
def field_jac(prm, sp, R, phi, Z, B, J, ws):
    """B[0:3] = (B_R, B_phi, B_Z); J[i, k] = d B_i / d x_k with x = (R, phi, Z) (plain partials).
    Returns psi. prm: psi_axis, F_edge, delta0, N, R_out."""
    tx, ty, c, nby, xk, ck = sp
    d = ws[6][0]
    psi_derivs(tx, ty, c, nby, R, Z, d, ws)
    p, pR, pZ, pRR, pRZ, pZZ = d[0], d[1], d[2], d[3], d[4], d[5]
    F, Fp = F_eval(xk, ck, p, prm[0])
    iR = 1.0 / R
    B[0] = -pZ * iR; B[1] = F * iR; B[2] = pR * iR
    J[0, 0] = -pRZ * iR + pZ * iR * iR; J[0, 1] = 0.0; J[0, 2] = -pZZ * iR
    J[1, 0] = Fp * pR * iR - F * iR * iR; J[1, 1] = 0.0; J[1, 2] = Fp * pZ * iR
    J[2, 0] = pRR * iR - pR * iR * iR; J[2, 1] = 0.0; J[2, 2] = pRZ * iR
    d0 = prm[2]
    if d0 != 0.0:
        Nc = prm[3]
        A = prm[1] * d0
        s = (R / prm[4]) ** Nc
        sn = np.sin(Nc * phi); cs = np.cos(Nc * phi)
        g = A * s * iR                      # (A/R) s
        gR = A * s * (Nc - 1.0) * iR * iR   # d/dR of (A/R) s
        B[0] += g * sn; B[1] += g * cs
        J[0, 0] += gR * sn; J[0, 1] += g * Nc * cs
        J[1, 0] += gR * cs; J[1, 1] += -g * Nc * sn
    return p


@njit(cache=True)
def scratch():
    return (np.empty((3, 4)), np.empty((3, 4)), np.empty((4, 4)), np.empty(4), np.empty(4),
            np.empty((2, 4)), np.empty((1, 6)))


@njit(cache=True)
def outside(prm, geo, psi, Z):
    # geo: Zmax, Zmin of the LCFS
    return (1.0 - psi / prm[0] >= 1.0) or (Z > geo[0]) or (Z < geo[1])


# ------------------------------------------------------------------ Boris full orbit
@njit(parallel=True, cache=True)
def fo_run(prm, sp, geo, X0, V0, qm, dt, nsteps, t_out, dE_out):
    N = X0.shape[0]
    for ip in prange(N):
        B = np.empty(3); J = np.empty((3, 3)); ws = scratch()
        x, y, z = X0[ip, 0], X0[ip, 1], X0[ip, 2]
        vx, vy, vz = V0[ip, 0], V0[ip, 1], V0[ip, 2]
        v20 = vx * vx + vy * vy + vz * vz
        t_out[ip] = np.nan; dEm = 0.0
        for n in range(-1, nsteps):
            R = np.sqrt(x * x + y * y); ph = np.arctan2(y, x)
            psi = field_jac(prm, sp, R, ph, z, B, J, ws)
            if n >= 0 and outside(prm, geo, psi, z):
                t_out[ip] = n * dt
                break
            cph, sph = x / R, y / R
            Bx = B[0] * cph - B[1] * sph; By = B[0] * sph + B[1] * cph; Bz = B[2]
            k = qm * dt * 0.5
            if n == -1:
                k = -0.5 * k   # half step back to start the leapfrog
            tx, ty, tz = k * Bx, k * By, k * Bz
            t2 = tx * tx + ty * ty + tz * tz
            px = vx + (vy * tz - vz * ty); py = vy + (vz * tx - vx * tz); pz = vz + (vx * ty - vy * tx)
            f = 2.0 / (1.0 + t2)
            sx, sy, sz = f * tx, f * ty, f * tz
            vx, vy, vz = vx + (py * sz - pz * sy), vy + (pz * sx - px * sz), vz + (px * sy - py * sx)
            if n >= 0:
                x += dt * vx; y += dt * vy; z += dt * vz
                if n % 1000 == 0:
                    e = abs((vx * vx + vy * vy + vz * vz) / v20 - 1.0)
                    if e > dEm:
                        dEm = e
        dE_out[ip] = dEm


# ------------------------------------------------------------------ guiding center
@njit(cache=True)
def gc_rhs3(prm, sp, R, phi, Z, vpar, mu, m, Q, out, B, J, ws):
    field_jac(prm, sp, R, phi, Z, B, J, ws)
    Bm = np.sqrt(B[0] ** 2 + B[1] ** 2 + B[2] ** 2)
    iB = 1.0 / Bm
    iR = 1.0 / R
    # physical gradient of |B|: (d/dR, (1/R) d/dphi, d/dZ)
    gR = (B[0] * J[0, 0] + B[1] * J[1, 0] + B[2] * J[2, 0]) * iB
    gP = (B[0] * J[0, 1] + B[1] * J[1, 1] + B[2] * J[2, 1]) * iB * iR
    gZ = (B[0] * J[0, 2] + B[1] * J[1, 2] + B[2] * J[2, 2]) * iB
    # curl B in cylindrical physical components
    cR = J[2, 1] * iR - J[1, 2]
    cP = J[0, 2] - J[2, 0]
    cZ = (B[1] + R * J[1, 0] - J[0, 1]) * iR
    bR, bP, bZ = B[0] * iB, B[1] * iB, B[2] * iB
    # curl b = curl B / B + (b x grad B) / B
    xR = bP * gZ - bZ * gP; xP = bZ * gR - bR * gZ; xZ = bR * gP - bP * gR
    kR = (cR + xR) * iB; kP = (cP + xP) * iB; kZ = (cZ + xZ) * iB
    kk = m * vpar / Q
    sR = B[0] + kk * kR; sP = B[1] + kk * kP; sZ = B[2] + kk * kZ
    spar = bR * sR + bP * sP + bZ * sZ
    f = mu / Q
    out[0] = (vpar * sR + f * xR) / spar
    out[1] = (vpar * sP + f * xP) / spar * iR
    out[2] = (vpar * sZ + f * xZ) / spar
    out[3] = -mu * (sR * gR + sP * gP + sZ * gZ) / (m * spar)
    return Bm


@njit(parallel=True, cache=True)
def gc_run(prm, sp, geo, Y0, mu, m, Q, dt, nsteps, t_out, dE_out, Yend):
    """Y0[:, 0:4] = R, phi, Z, vpar. Energy 0.5 m vpar^2 + mu B is exact in a static field.
    Yend gets the state at loss (or at the end of the run)."""
    N = Y0.shape[0]
    for ip in prange(N):
        y = Y0[ip].copy(); k1 = np.empty(4); k2 = np.empty(4); k3 = np.empty(4); k4 = np.empty(4)
        yt = np.empty(4); B = np.empty(3); J = np.empty((3, 3)); ws = scratch(); d = np.empty(6)
        Bm = gc_rhs3(prm, sp, y[0], y[1], y[2], y[3], mu[ip], m, Q, k1, B, J, ws)
        E0 = 0.5 * m * y[3] ** 2 + mu[ip] * Bm
        t_out[ip] = np.nan; dEm = 0.0
        h = dt
        for n in range(nsteps):
            gc_rhs3(prm, sp, y[0], y[1], y[2], y[3], mu[ip], m, Q, k1, B, J, ws)
            for j in range(4):
                yt[j] = y[j] + 0.5 * h * k1[j]
            gc_rhs3(prm, sp, yt[0], yt[1], yt[2], yt[3], mu[ip], m, Q, k2, B, J, ws)
            for j in range(4):
                yt[j] = y[j] + 0.5 * h * k2[j]
            gc_rhs3(prm, sp, yt[0], yt[1], yt[2], yt[3], mu[ip], m, Q, k3, B, J, ws)
            for j in range(4):
                yt[j] = y[j] + h * k3[j]
            gc_rhs3(prm, sp, yt[0], yt[1], yt[2], yt[3], mu[ip], m, Q, k4, B, J, ws)
            for j in range(4):
                y[j] += h / 6.0 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])
            psi_derivs(sp[0], sp[1], sp[2], sp[3], y[0], y[2], d, ws)
            if outside(prm, geo, d[0], y[2]):
                t_out[ip] = (n + 1) * dt
                break
            if n % 500 == 0:
                Bm = gc_rhs3(prm, sp, y[0], y[1], y[2], y[3], mu[ip], m, Q, yt, B, J, ws)
                e = abs((0.5 * m * y[3] ** 2 + mu[ip] * Bm) / E0 - 1.0)
                if e > dEm:
                    dEm = e
        dE_out[ip] = dEm
        for j in range(4):
            Yend[ip, j] = y[j]


@njit(cache=True)
def gc_trace(prm, sp, geo, y0, mu, m, Q, dt, nsteps, every, rec):
    """One guiding center; rec[k] = (t, R, phi, Z, vpar, psi) every `every` steps. Returns rows used."""
    y = y0.copy(); k1 = np.empty(4); k2 = np.empty(4); k3 = np.empty(4); k4 = np.empty(4)
    yt = np.empty(4); B = np.empty(3); J = np.empty((3, 3)); ws = scratch(); d = np.empty(6)
    k = 0; h = dt
    for n in range(nsteps):
        if n % every == 0 and k < rec.shape[0]:
            psi_derivs(sp[0], sp[1], sp[2], sp[3], y[0], y[2], d, ws)
            rec[k, 0] = n * dt; rec[k, 1] = y[0]; rec[k, 2] = y[1]; rec[k, 3] = y[2]; rec[k, 4] = y[3]; rec[k, 5] = d[0]
            k += 1
        gc_rhs3(prm, sp, y[0], y[1], y[2], y[3], mu, m, Q, k1, B, J, ws)
        for j in range(4):
            yt[j] = y[j] + 0.5 * h * k1[j]
        gc_rhs3(prm, sp, yt[0], yt[1], yt[2], yt[3], mu, m, Q, k2, B, J, ws)
        for j in range(4):
            yt[j] = y[j] + 0.5 * h * k2[j]
        gc_rhs3(prm, sp, yt[0], yt[1], yt[2], yt[3], mu, m, Q, k3, B, J, ws)
        for j in range(4):
            yt[j] = y[j] + h * k3[j]
        gc_rhs3(prm, sp, yt[0], yt[1], yt[2], yt[3], mu, m, Q, k4, B, J, ws)
        for j in range(4):
            y[j] += h / 6.0 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])
        psi_derivs(sp[0], sp[1], sp[2], sp[3], y[0], y[2], d, ws)
        if outside(prm, geo, d[0], y[2]):
            if k < rec.shape[0]:
                rec[k, 0] = (n + 1) * dt; rec[k, 1] = y[0]; rec[k, 2] = y[1]; rec[k, 3] = y[2]; rec[k, 4] = y[3]; rec[k, 5] = d[0]
                k += 1
            break
    return k


def pack(f, delta0=0.0, Ncoil=18):
    """Arrays for the kernels from an alphas.load() field object."""
    tx, ty, c = f.sp.tck
    nby = ty.size - P - 1
    sp = (np.ascontiguousarray(tx), np.ascontiguousarray(ty), np.ascontiguousarray(c), nby,
          np.ascontiguousarray(f.Fs.x), np.ascontiguousarray(f.Fs.c))
    R_out = float(f.outboard_R(1.0)[0]) if not hasattr(f, 'R_out') else f.R_out
    prm = np.array([f.psi_axis, f.F1, delta0, float(Ncoil), R_out])
    geo = np.array([f.Zlcfs_max, f.Zlcfs_min])
    return prm, sp, geo
