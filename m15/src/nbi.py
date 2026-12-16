"""nbi.py : Module 15 physics library (neutral beam deposition + fast-ion slowing down).

Sources (formulas, cited in writeup.md):
  * Beam stopping cross section: Suzuki et al., Plasma Phys. Control. Fusion 40, 2097 (1998),
    eq. 28, deuterium rows of Tables 2a (100 to 10000 keV/amu) and 3a (10 to 100 keV/amu).
    Coefficients copied from ASCOT5 src/suzuki.c (github.com/ascot4fusion/ascot5), which
    reproduces the paper's tables (magnetic-field column dropped, as ASCOT5 does).
    Pure D plasma (Zeff = 1), so the impurity term S_Z is not used.
  * Slowing down: Stix, Plasma Physics 14, 367 (1972):
        dv/dt = -(v / tau_s) (1 + v_c^3 / v^3)
    tau_s = Spitzer electron drag time, v_c = critical speed (E_c = 14.8 A_b T_e for a D beam in a
    pure D plasma times (1/2)^(2/3), i.e. 18.6 T_e). Electron heating rate 2E/tau_s, ion heating
    rate (2E/tau_s)(E_c/E)^(3/2).
  * Coulomb logarithm: NRL Plasma Formulary electron-ion form, lnL = 24 - ln(sqrt(n_e[cm^-3]) / T_e[eV]).
"""
import numpy as np

E_CH = 1.602176634e-19
EPS0 = 8.8541878128e-12
M_E = 9.1093837015e-31
M_D = 3.3435837724e-27
KEV = 1e3 * E_CH

# ---------------------------------------------------------------- profiles (assumed)
PROF = dict(n0=1.0e20, n_edge_frac=0.10, alpha_n=0.5, Te0_keV=20.0, Te_edge_keV=0.4, alpha_T=1.0)


def ne_of(psiN, P=PROF):
    x = np.clip(1.0 - psiN, 0.0, 1.0)
    n = P["n0"] * (P["n_edge_frac"] + (1 - P["n_edge_frac"]) * x ** P["alpha_n"])
    return np.where(psiN < 1.0, n, 0.0)


def Te_of(psiN, P=PROF):
    """keV. Ti = Te assumed."""
    x = np.clip(1.0 - psiN, 0.0, 1.0)
    T = P["Te_edge_keV"] + (P["Te0_keV"] - P["Te_edge_keV"]) * x ** P["alpha_T"]
    return np.where(psiN < 1.0, T, P["Te_edge_keV"])


# ---------------------------------------------------------------- Suzuki et al. 1998, eq. 28 (D beam)
A_HIGH_D = [14.1, 1.11, 0.408, 0.0105, 0.547, -0.0403, 0.345, -0.0288, -0.0971, 4.74e-3]
A_LOW_D = [-67.9, -1.22, 0.0814, 0.0139, 0.454, 0.465, -0.273, 0.0751, -0.0630, -5.08e-4]


def sigma_stop(E_per_amu_keV, ne, Te_keV):
    """Beam stopping cross section [m^2] for a D beam in pure D plasma (Suzuki 1998, eq. 28)."""
    E = float(E_per_amu_keV)
    A = A_LOW_D if E < 100.0 else A_HIGH_D
    lE = np.log(E)
    N = np.maximum(np.asarray(ne, float) * 1e-19, 1e-30)
    U = np.log(np.maximum(np.asarray(Te_keV, float), 1e-6))
    s = (A[0] * 1e-16 / E) * (1 + A[1] * lE + A[2] * lE ** 2) \
        * (1 + (1 - np.exp(-A[3] * N)) ** A[4] * (A[5] + A[6] * lE + A[7] * lE ** 2)) \
        * (1 + A[8] * U + A[9] * U ** 2)
    return s * 1e-4


def attenuate(s, ne, sig):
    """I(s)/I0 = exp(-int n sigma ds), trapezoid. Returns I and dI/ds deposition density."""
    k = ne * sig
    tau = np.concatenate([[0.0], np.cumsum(0.5 * (k[1:] + k[:-1]) * np.diff(s))])
    I = np.exp(-tau)
    return I, k * I


# ---------------------------------------------------------------- Stix 1972 slowing down
def coulomb_log(ne, Te_keV):
    return 24.0 - np.log(np.sqrt(ne * 1e-6) / (Te_keV * 1e3))


def tau_s(ne, Te_keV, m_b=M_D, Z_b=1.0):
    """Spitzer electron drag (slowing-down) time [s]:
    tau_s = 3 (2 pi)^(3/2) eps0^2 m_b T_e^(3/2) / (n_e Z_b^2 e^4 m_e^(1/2) lnL)."""
    Te = Te_keV * KEV
    lnL = coulomb_log(ne, Te_keV)
    return 3 * (2 * np.pi) ** 1.5 * EPS0 ** 2 * m_b * Te ** 1.5 / (ne * Z_b ** 2 * E_CH ** 4 * np.sqrt(M_E) * lnL)


def E_crit(Te_keV, m_b=M_D, m_i=M_D, zsum=1.0):
    """Critical energy [keV]: E_c = T_e (3 sqrt(pi)/4)^(2/3) (m_b/m_e) (m_e/m_i)^(2/3) zsum^(2/3),
    zsum = sum_j n_j Z_j^2 / n_e (=1 for pure D). Equals 14.8 A_b T_e [sum n_j Z_j^2/(n_e A_j)]^(2/3)."""
    return Te_keV * (3 * np.sqrt(np.pi) / 4) ** (2 / 3) * (m_b / M_E) * (M_E / m_i) ** (2 / 3) * zsum ** (2 / 3)


def g_int(x):
    """g(x) = int_0^x t/(1+t^3) dt (closed form)."""
    x = np.asarray(x, float)
    return (np.log((x * x - x + 1) / (x + 1) ** 2) / 6.0
            + (np.arctan((2 * x - 1) / np.sqrt(3)) + np.pi / 6) / np.sqrt(3))


def stix_ion_fraction(E0_over_Ec, Estop_over_Ec=0.0):
    """Fraction of E0 given to ions while slowing from E0 to Estop at fixed E_c (Stix 1972)."""
    x0 = np.sqrt(E0_over_Ec)
    xs = np.sqrt(Estop_over_Ec)
    return (g_int(x0) - g_int(xs)) / (x0 ** 2 / 2)


def stix_time(E0_over_Ec, ts, Estop_over_Ec=0.0):
    """t(E0 -> Estop) = (tau_s/3) ln[(1 + (E0/Ec)^1.5) / (1 + (Estop/Ec)^1.5)]."""
    return ts / 3 * np.log((1 + E0_over_Ec ** 1.5) / (1 + Estop_over_Ec ** 1.5))


def drag_step(E, Ec, ts, h):
    """Exact solution of the Stix drag over time h at fixed (Ec, ts):
    v^3 + v_c^3 decays as exp(-3h/ts). Returns new E and the energy given to electrons and ions
    (split exactly using g_int). Energies in any common unit."""
    x0 = np.sqrt(E / Ec)
    x1c = (x0 ** 3 + 1) * np.exp(-3 * h / ts) - 1
    x1 = np.cbrt(np.maximum(x1c, 0.0))
    E1 = Ec * x1 ** 2
    dW = E - E1
    dWi = 2 * Ec * (g_int(x0) - g_int(x1))
    return E1, dW - dWi, dWi
