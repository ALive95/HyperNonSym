"""Check the first-order equations and weighted energy of paper system (2.2)."""

import unittest
from pathlib import Path

import sympy as s

from main import load_system, substitute
from tools.gui_input import system_from_cells
from tools.presets import preset
from tools.symbolic import XI, clean, construct, kalman_analysis, zero


class BresseCattaneoTests(unittest.TestCase):
    def test_json_example_matches_the_preset(self):
        loaded = load_system(Path(__file__).resolve().parents[1] / 'examples/bresse_cattaneo.json')
        system = preset(7)
        self.assertEqual(loaded.A, system.A)
        self.assertEqual(loaded.B, system.B)

    def test_matches_all_eight_paper_equations_after_energy_normalization(self):
        system = preset(7)
        symbols = {str(p): p for p in system.parameters}
        a, ell, k0, m, tau, beta, gamma = (
            symbols[name] for name in ('a', 'ell', 'k0', 'm', 'tau_q', 'beta', 'gamma'))
        U = s.Matrix(s.symbols('v u z y phi eta theta q'))
        Ux = s.Matrix(s.symbols('vx ux zx yx phix etax thetax qx'))
        # The eight rows are transcribed independently from (2.2).
        paper_rhs = s.Matrix([
            -Ux[1] + U[3] + ell*U[5],
            -Ux[0] - ell*k0*U[4],
            -a*Ux[3],
            -a*Ux[2] - U[0] + m*Ux[6],
            -k0*Ux[5] + ell*k0*U[1],
            -k0*Ux[4] - ell*U[0] + gamma*U[5],
            Ux[7] + m*Ux[3],
            (beta*U[7] + Ux[6])/tau,
        ])
        T = s.diag(1, 1, 1, 1, 1, 1, 1, s.sqrt(tau))
        self.assertTrue(zero(system.A*T*Ux + system.B*T*U - T*paper_rhs))
        self.assertEqual(system.n, 8)
        self.assertEqual(len(system.parameters), 7)
        self.assertTrue(all(p.is_positive for p in system.parameters))

        # Recover exactly E'= -gamma*|eta|^2-beta*|q|^2 in physical coordinates.
        self.assertEqual(clean(T.H*T), s.diag(1, 1, 1, 1, 1, 1, 1, tau))
        self.assertEqual(clean(T.H*system.Bs*T), s.diag(0, 0, 0, 0, 0, gamma, 0, beta))
        physical_generator = T.inv()*system.L*T
        self.assertTrue(zero(physical_generator.H*T.H*T + T.H*T*physical_generator
                             - 2*T.H*system.Bs*T))

    def test_gui_preserves_physical_parameters_and_sqrt_relaxation_time(self):
        system = preset(7)
        settings = {str(p): {'value': '', 'assumption': 'Positive'} for p in system.parameters}
        settings['tau_q']['value'] = '4'
        rebuilt = system_from_cells(
            [[str(e) for e in row] for row in system.A.tolist()],
            [[str(e) for e in row] for row in system.B.tolist()], settings)
        self.assertEqual(rebuilt.A[6, 7], s.Rational(1, 2))
        beta = next(p for p in rebuilt.parameters if str(p) == 'beta')
        self.assertEqual(rebuilt.Bs[7, 7], beta/4)

    def test_unit_parameters_have_uniform_kalman_rank(self):
        system = substitute(preset(7), [f'{name}=1' for name in
                            ('a', 'ell', 'k0', 'm', 'tau_q', 'beta', 'gamma')])
        result = kalman_analysis(system)
        self.assertEqual((result['status'], result['rank']), ('verified', 8))
        self.assertGreater(len(result['blocks']), 1)
        polynomial = s.Poly(result['determinant'], XI)
        self.assertTrue(all(c > 0 for _, c in polynomial.terms()))

    def test_zero_mechanical_damping_has_an_exact_undamped_subspace(self):
        # This identity holds with the remaining physical parameters symbolic.
        system = substitute(preset(7), ['gamma=0'])
        parameters = {str(p): p for p in system.parameters}
        ell, k0 = parameters['ell'], parameters['k0']
        E = s.eye(8)
        T = s.Matrix.hstack(E[:, 4], E[:, 1] + s.I*XI/ell*E[:, 5])
        J = s.Matrix([[0, k0*(ell**2+XI**2)/ell], [-ell*k0, 0]])
        self.assertTrue(zero(system.Bs*T))
        self.assertTrue(zero(system.L*T-T*J))
        self.assertEqual(s.expand(J.charpoly().as_expr()
                         - s.Symbol('lambda')**2 - k0**2*(ell**2+XI**2)), 0)

    def test_gamma_zero_unit_example_is_rejected_before_asserting_decay(self):
        system = substitute(preset(7), [f'{name}={0 if name == "gamma" else 1}'
                            for name in ('a', 'ell', 'k0', 'm', 'tau_q', 'beta', 'gamma')])
        result = kalman_analysis(system)
        self.assertEqual((result['status'], result['rank']), ('failed', 6))
        with self.assertRaisesRegex(ValueError, 'Kalman condition fails'):
            construct(system, kalman=result)


if __name__ == '__main__':
    unittest.main()
