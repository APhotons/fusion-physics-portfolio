"""Fast checks against analytic limits and conservation laws, not full study reruns."""
from pathlib import Path
import importlib.util
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


gs = load("portfolio_gs", "m2/gs_solver.py")
ob = load("portfolio_orbits", "m3/orbits.py")
pic = load("portfolio_pic", "m4/pic1d.py")
disp = load("portfolio_dispersion", "m4/dispersion.py")
pic2 = load("portfolio_pic2d", "m6/pic2d.py")


class AnalyticChecks(unittest.TestCase):
    def test_equilibrium_second_order_convergence(self):
        # Solve the GS equation for a known analytic equilibrium on three grids.
        R0, eps, kappa, delta, A = 6.2, 0.32, 1.7, 0.33, -0.155
        exact = gs.CerfonFreidberg(eps, kappa, delta, A)
        boundary = gs.LevelSetBoundary(
            lambda R, Z: exact.Psi(R / R0, Z / R0),
            (R0 * (1-eps), R0 * (1+eps), -R0*kappa*eps, R0*kappa*eps),
            (R0, 0.0))
        h, errors = [], []
        for nR in [33, 65, 129]:
            op = gs.GSOperator(boundary, nR)
            source = ((1-A) * (op.Rin / R0)**2 + A) / R0**2
            numerical = op.solve(source)
            reference = exact.Psi(op.grid.RR / R0, op.grid.ZZ / R0)
            error = (numerical-reference)[op.inside]
            h.append(op.grid.hR)
            errors.append(float(np.sqrt(np.mean(error**2))))
        order = float(np.polyfit(np.log(h), np.log(errors), 1)[0])
        self.assertGreater(order, 1.8)
        self.assertLess(order, 2.3)
        self.assertLess(errors[-1], errors[0] / 10)
        print(f"GS convergence order (33/65/129 grids): {order:.5f}")

    def test_boris_uniform_field_conserves_energy(self):
        v0 = np.array([[1.0, 0.25, 0.4], [0.3, -1.2, 0.5]])
        result = ob.boris_push(ob.UniformField(1.0), np.zeros((2, 3)), v0,
                               m=1.0, Q=1.0, dt=0.05, nsteps=5000, save_every=100)
        energy = np.sum(result["v"]**2, axis=-1)
        error = float(np.max(np.abs(energy / np.sum(v0**2, axis=-1)-1)))
        self.assertLess(error, 1e-11)
        print(f"Boris maximum relative energy drift: {error:.3e}")

    def test_two_stream_pic_matches_analytic_growth(self):
        # Seed the maximally unstable cold mode and fit its late linear phase.
        k = np.sqrt(3/8)
        L = 2*np.pi/k
        x, v = pic.load_two_stream(8192, L, 1.0, quiet=True,
                                   seed_modes=[(1, 1e-5, 0.0)])
        result = pic.PIC1D(L, 128, x, v, dt=0.05).run(22.0, modes=(1,))
        t = result["t"]
        amplitude = np.abs(result["Ek"][:, 0])
        mask = (t >= 12) & (t <= 20)
        measured = float(np.polyfit(t[mask], np.log(amplitude[mask]), 1)[0])
        theory = 1/(2*np.sqrt(2))
        relative_error = abs(measured/theory-1)
        self.assertLess(relative_error, 0.02)
        print(f"Cold two-stream growth: {measured:.6f}; theory {theory:.6f}; error {relative_error:.3%}")

    def test_landau_root(self):
        # Standard least-damped Langmuir root for k*lambda_D=0.5.
        w = disp.landau_root(0.5)
        self.assertAlmostEqual(w.real, 1.4156619, places=6)
        self.assertAlmostEqual(w.imag, -0.1533595, places=6)

    def test_pic2d_charge_and_periodic_translation(self):
        rng = np.random.default_rng(7)
        grid = pic2.Grid2D(32, 24, 4.0, 3.0)
        x, y = rng.uniform(0, 4, 300), rng.uniform(0, 3, 300)
        q = rng.normal(size=300)
        idx, weights = pic2.cic_weights(x, y, grid)
        rho = pic2.deposit(idx, weights, q, grid)
        self.assertAlmostEqual(float(rho.sum()*grid.cell_area), float(q.sum()), places=11)
        idx2, w2 = pic2.cic_weights(x+grid.Lx, y-grid.Ly, grid)
        np.testing.assert_allclose(pic2.deposit(idx2, w2, q, grid), rho, rtol=1e-11, atol=1e-11)


if __name__ == "__main__":
    unittest.main(verbosity=2)
