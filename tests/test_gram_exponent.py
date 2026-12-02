"""Frequency orders must survive exact complex rational-field inversion."""
import unittest

import sympy as s

from tools.symbolic import EPS, XI, clean, gram_exponent


class GramExponentTests(unittest.TestCase):
    def test_large_dyadic_weights_preserve_the_exact_matrix(self):
        expression = (EPS**s.Rational(445,256)*(XI**2+1)
                      + EPS**s.Rational(221,128)*(XI**2-1)) / XI**2
        result = clean(s.Matrix([[expression, expression-expression]]))
        self.assertEqual(s.cancel(result[0,0]-expression), 0)
        self.assertEqual(result[0,1], 0)

    def test_complex_mixing_and_laurent_entries(self):
        a = s.Symbol("a", positive=True)
        mixing = s.Matrix([[1, s.I, 0], [0, 1, a], [0, 0, 1]])
        gram = mixing.H * s.diag(XI**-4, a*XI**2, XI**6) * mixing
        self.assertEqual(gram_exponent(gram, "high"), 2)
        self.assertEqual(gram_exponent(gram, "low"), 3)

    def test_agrees_with_cofactor_formula(self):
        rows = s.Matrix([[1, s.I*XI, 1/XI], [0, XI, 1], [0, 0, XI**2]])
        gram = rows.H * rows
        trace = s.cancel(sum(gram.minor_submatrix(i, i).det() for i in range(3)) / gram.det())
        numerator, denominator = [s.Poly(part, XI) for part in s.fraction(trace)]
        high = max(0, s.Rational(numerator.degree()-denominator.degree(), 2))
        low = max(0, s.Rational(min(m[0] for m,c in denominator.terms())
                               - min(m[0] for m,c in numerator.terms()), 2))
        self.assertEqual(gram_exponent(gram, "high"), high)
        self.assertEqual(gram_exponent(gram, "low"), low)

    def test_singular_gram_has_no_exponent(self):
        for regime in ("high", "low"):
            self.assertIsNone(gram_exponent(s.Matrix([[1, XI], [XI, XI**2]]), regime))


if __name__ == "__main__":
    unittest.main()
