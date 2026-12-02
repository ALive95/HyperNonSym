"""Mathematical regressions for the paper examples and exact certificates."""

import tempfile
import unittest
from pathlib import Path

import sympy as s

from main import load_system, substitute
from tools.presets import preset
from tools.report import generate_report, save_report
from tools.derivation import absorption_bounds, frequency_bound, multiplier_balance
from tools.symbolic import (EPS, XI, System, certify, clean, construct, cross,
                            in_matrix_span, kalman_analysis, p, positive_matrix_on,
                            positive_rational_on, select_tree, solve_constant_m, zero)


class ConstructionTests(unittest.TestCase):
    def test_three_by_three_m_and_cancellation(self):
        r = construct(preset(1))
        a, b = r.system.parameters
        info = r.nodes[0].mixed
        self.assertEqual(info["m"], b ** -2)
        self.assertTrue(info["valid"])
        self.assertEqual(s.expand(info["cancellation"][0]), a ** 2 - b ** 2)
        self.assertEqual(r.exponent, 1)
        self.assertEqual(len(r.terms), 4)  # One correction per mixed child, not two.
        expected = s.Matrix([[s.Rational(1, 2), s.I*a*EPS/(2*XI), EPS/(2*XI**2)],
                             [-s.I*a*EPS/(2*XI), s.Rational(1, 2), a*EPS/(b*XI**2)],
                             [EPS/(2*XI**2), a*EPS/(b*XI**2), s.Rational(1, 2)]])
        self.assertTrue(zero(r.H - expected))

    def test_three_by_three_cancellation_rebuilds_weights(self):
        r = construct(substitute(preset(1), ["a=b"]))
        self.assertEqual(r.exponent, 0)
        self.assertTrue(r.nodes[0].mixed["cancelled"])
        self.assertEqual(r.nodes[2].index, 2)
        self.assertFalse(r.terms[2].weight.has(XI))

    def test_timoshenko_m_and_equal_wave_speed(self):
        r = construct(preset(2))
        a = next(x for x in r.system.parameters if str(x) == "a")
        self.assertEqual(r.nodes[0].mixed["m"], 1)
        # a is positive: the nonzero factor (a+1) is correctly removed.
        self.assertEqual(s.expand((a+1)*r.nodes[0].mixed["cancellation"][0]), a**2 - 1)
        self.assertEqual([n.name for n in r.nodes], ["Bs", "Bs A", "Bs Ba", "Bs Ba A"])
        self.assertEqual((r.nodes[-1].inherited, r.nodes[-1].index, r.exponent), (1, 2, 1))
        cancelled = construct(substitute(preset(2), ["a=1"]))
        self.assertEqual((cancelled.nodes[-1].inherited, cancelled.nodes[-1].index, cancelled.exponent), (0, 3, 0))

    def test_memory_cancellation(self):
        r = construct(preset(3))
        c, d = r.system.parameters
        info = r.nodes[1].mixed
        self.assertEqual(info["m"], 1)
        self.assertEqual(info["cancellation"], [c**2 + d**2 - 1])
        self.assertEqual([n.name for n in r.nodes], ["Bs", "Bs A", "Bs A A", "Bs A Ba", "Bs A Ba A"])
        cancelled = construct(substitute(preset(3), ["c=3/5", "d=4/5"]))
        self.assertEqual(cancelled.exponent, 0)

    def test_mixed_low_uses_kalman_and_recovers_beta_two(self):
        r = construct(preset(1), "low")
        self.assertEqual((r.method, r.exponent), ("kalman", 2))
        self.assertEqual(len(r.terms), 2)

    def test_unverified_mixed_assumptions_fall_back(self):
        A = s.Matrix([[-2, -3, -2], [-3, -2, 0], [-2, 0, 2]])
        Bs = s.Matrix([[4, 2, 0], [2, 1, 0], [0, 0, 0]])
        Ba = s.Matrix([[0, -1, 3], [1, 0, 0], [-3, 0, 0]])
        r = construct(System(A, Bs + Ba))
        self.assertEqual(r.method, "kalman")
        self.assertIsNone(r.nodes[0].mixed["m"])
        self.assertFalse(r.H.free_symbols - {XI, EPS})

    def test_either_path_preference_depends_on_regime(self):
        sys = System(s.Matrix([[0, 1], [1, 0]]), s.Matrix([[1, 1], [-1, 0]]))
        high, low = construct(sys), construct(sys, "low")
        self.assertEqual(high.nodes[1].name, "Bs A")
        self.assertEqual(low.nodes[1].name, "Bs Ba")
        self.assertEqual((high.exponent, low.exponent), (0, 0))

    def test_right_path_derivative_cancellation(self):
        r = construct(substitute(preset(6), ["a=b"]))
        self.assertEqual(r.exponent, 0)
        self.assertEqual(r.terms[0].weight, EPS)
        general = construct(preset(6))
        self.assertEqual(general.exponent, 1)
        self.assertTrue(general.nodes[0].mixed["right_cancellation"])

    def test_sugimoto_fallback_and_exponents(self):
        sys = preset(5)
        high, low = construct(sys), construct(sys, "low")
        self.assertEqual(high.kalman["status"], "verified")
        self.assertEqual((high.method, high.exponent), ("tree", 1))
        self.assertEqual(construct(sys, method="kalman").exponent, 1)
        self.assertEqual((low.method, low.exponent), ("tree", 1))

    def test_full_damping_needs_no_correction(self):
        r = construct(System(s.eye(1), s.eye(1)))
        self.assertEqual(r.terms, [])
        self.assertEqual(r.D, s.eye(1))
        self.assertEqual(r.exponent, 0)
        self.assertEqual(certify(r)["status"], "verified")

    def test_initial_energy_uses_Bs_not_Bs_squared(self):
        sys = System(s.eye(2), s.diag(2, 3))
        r = construct(sys)
        self.assertEqual(r.D, s.diag(2, 3))


class AlgebraTests(unittest.TestCase):
    def test_kalman_progress_identifies_expensive_stages(self):
        messages = []
        sys = System(s.Matrix([[0, 1], [1, 0]]), s.diag(1, 0))
        result = kalman_analysis(sys, progress=messages.append)
        self.assertEqual(result['status'], 'verified')
        self.assertTrue(any('symbolic rank' in message for message in messages))
        self.assertTrue(any('determinant' in message for message in messages))

    def test_tree_construction_can_assume_the_kalman_condition(self):
        result = construct(preset(2), check_kalman=False)
        self.assertEqual(result.kalman['status'], 'not_checked')
        self.assertIsNone(result.kalman['rank'])
        self.assertIsNone(result.kalman['determinant'])
        self.assertEqual((result.method, result.exponent), ('tree', 1))

    def test_derivative_against_independent_real_ODE_chain_rule(self):
        sys = System(s.Matrix([[1, 2], [2, -1]]), s.Matrix([[2, 3], [-3, 0]]))
        P, Q = s.Matrix([[1, 2], [0, 1]]), s.I * XI * s.Matrix([[0, 1], [2, -1]])
        K = cross(P, Q)
        x, y = s.symbols("x:2", real=True), s.symbols("y:2", real=True)
        z = s.Matrix([x[i] + s.I * y[i] for i in range(2)])
        zdot = -sys.L * z
        F = s.expand((z.H * K * z)[0])
        chain = sum(s.diff(F, x[i]) * s.re(zdot[i]) + s.diff(F, y[i]) * s.im(zdot[i]) for i in range(2))
        matrix_derivative = -(z.H * (sys.L.H * K + K * sys.L) * z)[0]
        self.assertEqual(s.expand(chain - matrix_derivative), 0)

    def test_integrated_derivative_uses_skew_part(self):
        symmetric = s.Matrix([[1, 2], [2, 3]])
        self.assertTrue(zero(cross(s.eye(2), s.I * XI * symmetric)))
        antisymmetric = s.Matrix([[0, 1], [-1, 0]])
        self.assertFalse(zero(cross(s.eye(2), s.I * XI * antisymmetric)))

    def test_m_is_a_single_identity_solution(self):
        m, residual = solve_constant_m(s.Matrix([[-2, 0], [0, -3]]), s.eye(2))
        self.assertIsNone(m)
        self.assertTrue(residual)

    def test_scalar_matrix_span_is_stricter_than_row_span(self):
        self.assertFalse(in_matrix_span(s.diag(1, 0), [s.eye(2)]))
        self.assertTrue(in_matrix_span(3*s.eye(2), [s.eye(2)]))

    def test_strict_admissibility(self):
        self.assertEqual(p(1), 1)
        for k in range(2, 12):
            self.assertTrue(s.Rational(1, 2**k) < p(k) - p(k-1) < s.Rational(1, 2**(k-1)))

    def test_generic_rank_is_not_uniform_kalman(self):
        sys = System(s.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
                     s.Matrix([[1, 0, 1], [0, 0, 1], [-1, -1, 0]]))
        k = kalman_analysis(sys)
        self.assertEqual(k["rank"], 3)
        self.assertEqual(k["status"], "failed")
        self.assertEqual(k["determinant"].subs(XI, 1), 0)
        with self.assertRaisesRegex(ValueError, "Kalman"):
            construct(sys)

    def test_nondissipative_system_is_rejected(self):
        sys = System(s.eye(2), s.zeros(2))
        self.assertEqual(kalman_analysis(sys)["status"], "failed")

    def test_higher_kalman_order_can_recover_an_exceptional_frequency(self):
        A = s.Matrix([[0, 0, 1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, -1, 0, 1]])
        Ba = s.Matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])
        sys = System(A, Ba + s.diag(1, 1, 0, 0))
        first = sys.Bs.col_join(sys.Bs*(s.I*XI*A+Ba))
        self.assertEqual(first.rank(), 4)
        self.assertEqual(first.subs(XI, 1).rank(), 3)
        k = kalman_analysis(sys)
        self.assertEqual(k["status"], "verified")
        self.assertGreater(len(k["blocks"]), 2)

    def test_invalid_structural_inputs(self):
        for A, B in [(s.Matrix([[0, 1], [0, 0]]), s.eye(2)), (s.eye(2), -s.eye(2)),
                     (s.eye(2), s.eye(3)), (s.Matrix([[s.Float(1)]]), s.eye(1))]:
            with self.assertRaises(ValueError):
                System(A, B)

    def test_substitutions_recompute_degenerate_rank(self):
        sys = substitute(preset(1), ["a=0"])
        self.assertEqual(kalman_analysis(sys)["status"], "failed")


class CertificateTests(unittest.TestCase):
    def test_exact_interval_root_checks(self):
        self.assertTrue(positive_rational_on(XI**2, 0, 1))
        self.assertTrue(positive_rational_on(1/XI**2, 1, s.oo))
        self.assertFalse(positive_rational_on((XI-2)**2, 1, s.oo))
        self.assertFalse(positive_rational_on((XI-s.Rational(1, 2))**2, 0, 1))
        self.assertFalse(positive_rational_on(1/(XI-2), 1, s.oo))
        self.assertFalse(positive_rational_on(0, 0, 1))

    def test_damped_wave_uniform_certificates_both_regimes(self):
        sys = System(s.Matrix([[0, 1], [1, 0]]), s.diag(1, 0))
        for regime, exponent in (("high", 0), ("low", 1)):
            r = construct(sys, regime)
            certificate = certify(r)
            self.assertEqual(certificate["status"], "verified")
            self.assertEqual(r.exponent, exponent)
            H, D = r.H.subs(EPS, certificate["epsilon"]), r.D.subs(EPS, certificate["epsilon"])
            scale = XI**((-2 if regime == "high" else 2)*exponent)
            self.assertTrue(positive_matrix_on(clean(D-certificate["c"]*scale*s.eye(2)),
                                               certificate["lower"], certificate["upper"]))

    def test_mixed_high_uniform_certificate(self):
        for assignments, exponent in [(["a=2", "b=1"], 1), (["a=1", "b=1"], 0)]:
            r = construct(substitute(preset(1), assignments))
            self.assertEqual(r.exponent, exponent)
            self.assertEqual(certify(r)["status"], "verified")

    def test_kalman_low_uniform_certificate(self):
        r = construct(substitute(preset(1), ["a=2", "b=1"]), "low")
        self.assertEqual((r.method, r.exponent), ("kalman", 2))
        self.assertEqual(certify(r)["status"], "verified")

    def test_symbolic_parameters_do_not_receive_numeric_certificate(self):
        self.assertEqual(certify(construct(preset(1)))["status"], "not_attempted")

    def test_reports_and_json_input(self):
        sys = load_system(Path(__file__).resolve().parents[1] / "examples/damped_wave.json")
        r = construct(sys)
        report = generate_report(r)
        self.assertIn("Final energy inequality", report)
        self.assertIn("simplified component equality", report)
        self.assertNotIn(r"\Sigma", report)
        self.assertNotIn("Verification status", report)
        self.assertNotIn("Interpretation of the exponent", report)
        with tempfile.TemporaryDirectory() as directory:
            paths = save_report(r, Path(directory) / "report")
            self.assertTrue(all(path.is_file() for path in paths))
            tex = paths[1].read_text(encoding="utf-8")
            self.assertIn(r"\documentclass", tex)
            self.assertIn(r"\frac{d}{dt}\Phi_{1}", tex)


class DerivationTests(unittest.TestCase):
    def test_stepwise_report_preserves_the_equal_speed_cancellation(self):
        result = construct(substitute(preset(2), ["a=1"]))
        report = generate_report(result, inequalities=True)
        self.assertEqual(report.count("Extra functional $"), 2)
        self.assertEqual(report.count(r"\frac{d}{dt}\Phi_"), 3)
        self.assertIn(r"\textcolor{orange}{\kappa b^{2} \epsilon^{m_{3}}|z_{2}|^2}", report)
        self.assertIn(r"\textcolor{blue}{\kappa b^{2} \epsilon^{m_{2}}|z_{1}|^2}", report)
        self.assertIn(r"\right)\epsilon^{\rho},\qquad \rho=\frac{3}{16}", report)
        self.assertIn(r"(1-3\kappa)b|z_{4}|^2", report)
        self.assertIn(r"\frac{d}{dt}\mathcal L+\lambda_0\mathcal L\leq0", report)
        self.assertNotIn(r"\Sigma", report)
        self.assertNotIn("simplified component equality", report)

    def test_timoshenko_cattaneo_stepwise_reports_absorb_mixed_squares(self):
        system = substitute(preset(4), ["c=1", "d=1", "k=1"])
        high = generate_report(construct(system, "high"), inequalities=True)
        self.assertIn(r"\left|z_{2} + z_{6}\right|^2\geq", high)
        self.assertIn(r"-\textcolor{blue}{\left(\epsilon^{m_{2}}|z_{6}|^2\right)}", high)
        self.assertIn(r"\lambda_0\,\frac{1}{\xi^{2}}\mathcal L\leq0", high)
        low = generate_report(construct(system, "low"), inequalities=True)
        self.assertIn("invertible change of Fourier coordinates", low)
        self.assertIn(r"\lambda_0\,\xi^{10}\mathcal L\leq0", low)

    def test_balances_sum_to_the_actual_energy_derivative(self):
        result = construct(preset(2))
        G, R = result.system.Bs.copy(), s.zeros(4)
        for term in result.terms:
            recovered, remainder = multiplier_balance(result.system, term)
            self.assertTrue(zero(remainder-recovered+result.system.L.H*term.matrix+term.matrix*result.system.L))
            if term.auxiliary:
                self.assertTrue(zero(recovered))
                self.assertIn("mixed-case auxiliary functional", term.label)
            G += recovered
            R += remainder
        self.assertTrue(zero(G-R-result.D))

    def test_timoshenko_absorption_has_the_expected_recovered_weights(self):
        result = construct(preset(2))
        G = result.system.Bs + sum((multiplier_balance(result.system, term)[0]
                                  for term in result.terms), s.zeros(4))
        a, b = result.system.parameters
        expected = s.diag(b**2*EPS/XI**2, b**2*EPS**s.Rational(11,8)/XI**2, a**2*b**2*EPS, b)
        self.assertTrue(zero(G-expected))
        bounds = absorption_bounds(result, G)
        self.assertTrue(bounds["small"])
        self.assertEqual(bounds["scale"], XI**-2)
        # The sufficient analytic bound implies a uniform positive matrix bound.
        values = {a: 2, b: 1, EPS: s.Rational(1, 2**32)}
        self.assertLess(bounds["theta"].subs(values), s.Rational(1, 2))
        self.assertLess(bounds["sigma"].subs(values), s.Rational(1, 4))
        self.assertTrue(positive_matrix_on(clean((result.D-G/2).subs(values)), 1, s.oo))

    def test_frequency_bounds_respect_the_frequency_regime(self):
        self.assertEqual(frequency_bound(2/XI+3/XI**2, "high"), 5)
        self.assertEqual(frequency_bound(2*XI+3*XI**2, "low"), 5)
        self.assertIsNone(frequency_bound(XI, "high"))
        self.assertIsNone(frequency_bound(1/XI, "low"))
        self.assertEqual(frequency_bound(2+3*XI**2, "high", lower=True), 5)


if __name__ == "__main__":
    unittest.main()
