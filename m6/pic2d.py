"""
pic2d.py : a compact 2D3V electrostatic particle-in-cell (PIC) code.

Normalized units
----------------
* time in 1/omega_p (omega_p of the reference density n0 = 1)
* electrons: charge -1, mass 1 per unit weight, so q/m = -1 and eps0 = 1
* lengths in Debye lengths lambda_D = v_th / omega_p when a temperature is
  set (v_th = 1); for cold runs lengths are simply in the same units as dx
* ions are an immobile uniform neutralizing background (the k = 0 Fourier
  mode of the charge density is dropped)
* uniform background magnetic field B0 = (Bx, By, Bz).  For electrons the
  cyclotron frequency is omega_c = |B0| (because |q|/m = 1).

Numerics
--------
* periodic box Lx by Ly, grid nx by ny, arrays indexed [ix, iy]
* cloud-in-cell (bilinear) deposition and interpolation with the same weights
  (momentum-conserving scheme, no self-force)
* FFT Poisson solve with the finite-difference Laplacian eigenvalues
  K^2 = sum (2 sin(k dx / 2) / dx)^2 and the centered-difference gradient
  kappa = sin(k dx) / dx, i.e. exactly the standard second-order scheme
  (Birdsall and Langdon) done in Fourier space
* leapfrog in time with the Boris rotation for v x B
* optional guiding-center (E x B drift) mover for strongly magnetized runs

Everything is vectorized numpy.  The array module can be swapped for CuPy
(see README.md) because only numpy functions that CuPy also provides are used.
"""
import numpy as np

xp = np  # array module; README explains a CuPy swap


class Grid2D:
    """Periodic 2D grid plus the spectral Poisson solver."""

    def __init__(self, nx, ny, Lx, Ly, smooth=None):
        self.nx, self.ny = int(nx), int(ny)
        self.Lx, self.Ly = float(Lx), float(Ly)
        self.dx, self.dy = self.Lx / self.nx, self.Ly / self.ny
        self.cell_area = self.dx * self.dy
        kx = 2 * np.pi * np.fft.fftfreq(self.nx, d=self.dx)
        ky = 2 * np.pi * np.fft.rfftfreq(self.ny, d=self.dy)
        KX, KY = np.meshgrid(kx, ky, indexing="ij")
        self.kx, self.ky = KX, KY
        # finite-difference Laplacian eigenvalues
        K2 = (2 * np.sin(KX * self.dx / 2) / self.dx) ** 2 + \
             (2 * np.sin(KY * self.dy / 2) / self.dy) ** 2
        K2[0, 0] = 1.0
        # centered-difference gradient eigenvalues
        self.kapx = np.sin(KX * self.dx) / self.dx
        self.kapy = np.sin(KY * self.dy) / self.dy
        inv = 1.0 / K2
        inv[0, 0] = 0.0  # neutralizing background: drop k = 0
        if smooth is not None:
            # binomial (1 2 1) filter applied twice in each direction
            # (once on deposit, once on interpolate in the usual language)
            S = (np.cos(KX * self.dx / 2) ** 2 * np.cos(KY * self.dy / 2) ** 2) ** int(smooth)
            inv = inv * S
        self.inv_K2 = xp.asarray(inv)
        self.kapx_d = xp.asarray(self.kapx)
        self.kapy_d = xp.asarray(self.kapy)

    def solve(self, rho):
        """Return phi, Ex, Ey (real arrays) and rho_k for charge density rho."""
        rho_k = xp.fft.rfft2(rho)
        phi_k = rho_k * self.inv_K2          # -lap(phi) = rho  ->  phi_k = rho_k / K^2
        Ex = xp.fft.irfft2(-1j * self.kapx_d * phi_k, s=(self.nx, self.ny))
        Ey = xp.fft.irfft2(-1j * self.kapy_d * phi_k, s=(self.nx, self.ny))
        phi = xp.fft.irfft2(phi_k, s=(self.nx, self.ny))
        return phi, Ex, Ey, rho_k, phi_k


def cic_weights(x, y, grid):
    """Indices and bilinear weights of each particle's four nearest nodes."""
    xs = x / grid.dx
    ys = y / grid.dy
    i = xp.floor(xs).astype(xp.int64)
    j = xp.floor(ys).astype(xp.int64)
    fx = xs - i
    fy = ys - j
    i %= grid.nx
    j %= grid.ny
    ip = (i + 1) % grid.nx
    jp = (j + 1) % grid.ny
    ny = grid.ny
    idx = (i * ny + j, ip * ny + j, i * ny + jp, ip * ny + jp)
    w = ((1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy)
    return idx, w


def deposit(idx, w, q, grid):
    """Charge density from particles of charge q (scalar or per-particle)."""
    n = grid.nx * grid.ny
    rho = xp.zeros(n)
    for ii, ww in zip(idx, w):
        rho += xp.bincount(ii, weights=ww * q, minlength=n)
    return rho.reshape(grid.nx, grid.ny) / grid.cell_area


def gather(field, idx, w):
    f = field.ravel()
    return f[idx[0]] * w[0] + f[idx[1]] * w[1] + f[idx[2]] * w[2] + f[idx[3]] * w[3]


def mode_amplitude(Fk, grid, m, n):
    """Complex Fourier amplitude of mode (m, n) from an rfft2 array.

    Mode (m, n) means k = (2 pi m / Lx, 2 pi n / Ly); n may be negative.
    Normalized so that a field A cos(k.x) gives |amplitude| = A / 2.
    """
    norm = grid.nx * grid.ny
    if n >= 0:
        return Fk[m % grid.nx, n] / norm
    return np.conj(Fk[(-m) % grid.nx, -n]) / norm


class PIC2D:
    """2D3V electrostatic PIC for electrons on a fixed neutralizing background."""

    def __init__(self, grid, dt, B0=(0.0, 0.0, 0.0), qm=-1.0):
        self.g = grid
        self.dt = float(dt)
        self.B0 = np.asarray(B0, dtype=float)
        self.qm = float(qm)
        self.t = 0.0
        self.step_count = 0

    # ------------------------------------------------------------------ load
    def load(self, x, y, vx, vy, vz=None, weight=None, n0=1.0):
        """Load particles at t = 0 (velocities given at t = 0).

        weight: physical electrons per macro-particle in normalized units.
        Default gives a mean electron density n0 over the whole box.
        """
        g = self.g
        self.x = xp.asarray(x, dtype=float) % g.Lx
        self.y = xp.asarray(y, dtype=float) % g.Ly
        self.vx = xp.asarray(vx, dtype=float).copy()
        self.vy = xp.asarray(vy, dtype=float).copy()
        self.vz = xp.zeros_like(self.vx) if vz is None else xp.asarray(vz, dtype=float).copy()
        self.N = self.x.size
        if weight is None:
            weight = n0 * g.Lx * g.Ly / self.N
        self.w = float(weight)
        self.q = -self.w            # charge per macro-particle (electrons)
        self.m = self.w             # mass per macro-particle (q/m = -1)
        self._fields()
        # push velocities back half a step: v(-dt/2)
        self._push_v(-0.5 * self.dt)
        self.ke_half_prev = self._ke()
        self.history = {k: [] for k in ("t", "KE", "FE", "TE", "Px", "Py")}

    # --------------------------------------------------------------- fields
    def _fields(self):
        g = self.g
        self.idx, self.wts = cic_weights(self.x, self.y, g)
        rho_e = deposit(self.idx, self.wts, self.q, g)
        self.rho = rho_e  # background enters through the dropped k = 0 mode
        self.phi, self.Ex, self.Ey, self.rho_k, self.phi_k = g.solve(self.rho)
        self.Exp = gather(self.Ex, self.idx, self.wts)
        self.Eyp = gather(self.Ey, self.idx, self.wts)

    def field_energy(self):
        g = self.g
        return 0.5 * float(xp.sum(self.Ex ** 2 + self.Ey ** 2)) * g.cell_area

    def _ke(self):
        return 0.5 * self.m * float(xp.sum(self.vx ** 2 + self.vy ** 2 + self.vz ** 2))

    # ----------------------------------------------------------------- push
    def _push_v(self, h):
        """Boris velocity update over a time h with E at particles and uniform B0."""
        a = self.qm * 0.5 * h
        vmx = self.vx + a * self.Exp
        vmy = self.vy + a * self.Eyp
        vmz = self.vz
        if np.any(self.B0 != 0):
            tx, ty, tz = (self.qm * 0.5 * h) * self.B0
            t2 = tx * tx + ty * ty + tz * tz
            sx, sy, sz = 2 * tx / (1 + t2), 2 * ty / (1 + t2), 2 * tz / (1 + t2)
            # v' = v- + v- x t
            vpx = vmx + (vmy * tz - vmz * ty)
            vpy = vmy + (vmz * tx - vmx * tz)
            vpz = vmz + (vmx * ty - vmy * tx)
            # v+ = v- + v' x s
            vmx, vmy, vmz = (vmx + (vpy * sz - vpz * sy),
                             vmy + (vpz * sx - vpx * sz),
                             vmz + (vpx * sy - vpy * sx))
        self.vx = vmx + a * self.Exp
        self.vy = vmy + a * self.Eyp
        self.vz = vmz

    def step(self, record=True):
        """One leapfrog step: v(n-1/2) -> v(n+1/2), x(n) -> x(n+1)."""
        fe = self.field_energy() if record else None
        px_prev = float(xp.sum(self.vx)) * self.m if record else None
        py_prev = float(xp.sum(self.vy)) * self.m if record else None
        self._push_v(self.dt)
        if record:
            ke_new = self._ke()
            ke = 0.5 * (self.ke_half_prev + ke_new)   # KE at integer time n
            self.ke_half_prev = ke_new
            h = self.history
            h["t"].append(self.t)
            h["KE"].append(ke)
            h["FE"].append(fe)
            h["TE"].append(ke + fe)
            h["Px"].append(0.5 * (px_prev + float(xp.sum(self.vx)) * self.m))
            h["Py"].append(0.5 * (py_prev + float(xp.sum(self.vy)) * self.m))
        g = self.g
        self.x = (self.x + self.vx * self.dt) % g.Lx
        self.y = (self.y + self.vy * self.dt) % g.Ly
        self.t += self.dt
        self.step_count += 1
        self._fields()

    def density(self):
        """Electron number density on the grid (positive numbers)."""
        return -self.rho / 1.0


class GuidingCenter2D:
    """Strongly magnetized limit: particles move with v = E x B / B^2, B = B0 z.

    Second-order midpoint (RK2) time integration.  Units: density n_s of the
    strip region = 1 and B0 = 1 give the diocotron frequency omega_D = n_s / B0 = 1.
    """

    def __init__(self, grid, dt, B0=1.0):
        self.g = grid
        self.dt = float(dt)
        self.B0 = float(B0)
        self.t = 0.0
        self.history = {k: [] for k in ("t", "FE", "Ycm")}

    def load(self, x, y, weight):
        self.x = xp.asarray(x, dtype=float) % self.g.Lx
        self.y = xp.asarray(y, dtype=float) % self.g.Ly
        self.w = float(weight)
        self.q = -self.w
        self.N = self.x.size
        self._v = self._fields(self.x, self.y)

    def _fields(self, x, y):
        g = self.g
        idx, wts = cic_weights(x, y, g)
        self.rho = deposit(idx, wts, self.q, g)
        self.phi, self.Ex, self.Ey, self.rho_k, self.phi_k = g.solve(self.rho)
        Exp = gather(self.Ex, idx, wts)
        Eyp = gather(self.Ey, idx, wts)
        # E x B / B^2 with B along z:  (Ey, -Ex) / B0
        return Eyp / self.B0, -Exp / self.B0

    def field_energy(self):
        return 0.5 * float(xp.sum(self.Ex ** 2 + self.Ey ** 2)) * self.g.cell_area

    def step(self, record=True):
        g = self.g
        if record:
            self.history["t"].append(self.t)
            self.history["FE"].append(self.field_energy())
            self.history["Ycm"].append(float(xp.mean(self.y)))
        vx1, vy1 = self._v                       # drift at the current positions
        xm = self.x + 0.5 * self.dt * vx1
        ym = self.y + 0.5 * self.dt * vy1
        vx2, vy2 = self._fields(xm, ym)          # midpoint drift
        self.x = (self.x + self.dt * vx2) % g.Lx
        self.y = (self.y + self.dt * vy2) % g.Ly
        self.t += self.dt
        self._v = self._fields(self.x, self.y)   # fields consistent with positions

    def density(self):
        return -self.rho


# ---------------------------------------------------------------- loaders
def lattice(nx_p, ny_p, Lx, Ly, x0=0.0, y0=0.0, ylo=None, yhi=None):
    """Uniform lattice of nx_p by ny_p particles (quiet start)."""
    if ylo is None:
        ylo, yhi = 0.0, Ly
    xs = (np.arange(nx_p) + 0.5) * (Lx / nx_p) + x0
    ys = ylo + (np.arange(ny_p) + 0.5) * ((yhi - ylo) / ny_p) + y0
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    return X.ravel(), Y.ravel()
