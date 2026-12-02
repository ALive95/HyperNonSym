"""Exact examples. Presets 1--3 use the signs printed in NonSym Section 9."""

import sympy as s

from tools.symbolic import System


NAMES = {
    1: "3x3 system with cancellation (Section 9.1)",
    2: "Timoshenko (Section 9.2)",
    3: "Timoshenko with memory (Section 9.3)",
    4: "Timoshenko-Cattaneo (original repository preset)",
    5: "Sugimoto (Example 2.8)",
    6: "Two transport equations (Section 2.2.1)",
    7: "Bresse-Cattaneo (Said-Houari-Hamadouche, system 2.2)",
}


def preset(number):
    a, b = s.symbols("a b", real=True, nonzero=True)
    c, d, k = s.symbols("c d k", positive=True)
    if number == 1:
        A = s.Matrix([[0, a, 0], [a, 0, 0], [0, 0, b]])
        B = s.Matrix([[1, 0, 1], [0, 0, 0], [-1, 0, 0]])
    elif number == 2:
        a, b = s.symbols("a b", positive=True)
        A = s.Matrix([[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, -a], [0, 0, -a, 0]])
        B = s.Matrix([[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0], [-1, 0, 0, b]])
    elif number == 3:
        A = s.Matrix([[0, 0, -1, 0, 0], [0, 0, 0, -c, d], [-1, 0, 0, 0, 0],
                      [0, -c, 0, 0, 0], [0, d, 0, 0, 0]])
        B = s.zeros(5)
        B[0, 1], B[1, 0], B[4, 4] = 1, -1, 1
    elif number == 4:
        A = s.Matrix([[0, 0, -1, 0, 0, 0], [0, 0, 0, -c, d, 0], [-1, 0, 0, 0, 0, 0],
                      [0, -c, 0, 0, 0, 0], [0, d, 0, 0, 0, k], [0, 0, 0, 0, k, 0]])
        B = s.zeros(6)
        B[0, 1], B[1, 0], B[5, 5] = -1, 1, 1
    elif number == 5:
        a, omega, Omega, damping = s.symbols("a omega Omega damping", positive=True)
        A = s.diag(a, 0, 0)
        B = s.Matrix([[0, Omega, 0], [-Omega, damping, omega], [0, -omega, 0]])
    elif number == 6:
        A, B = s.diag(a, b), s.Matrix([[1, -1], [1, 0]])
    elif number == 7:
        # Paper order (v,u,z,y,phi,eta,theta,q), with the last component
        # rescaled to sqrt(tau_q)*q. This makes A symmetric and turns the
        # paper's energy diag(1,...,1,tau_q) into the Euclidean energy.
        a, ell, k0, m, tau_q, beta, gamma = s.symbols(
            "a ell k0 m tau_q beta gamma", positive=True)
        A, B = s.zeros(8), s.zeros(8)
        for i, j, value in ((0, 1, -1), (2, 3, -a), (4, 5, -k0),
                            (3, 6, m), (6, 7, 1 / s.sqrt(tau_q))):
            A[i, j] = A[j, i] = value
        for i, j, value in ((0, 3, 1), (0, 5, ell), (1, 4, -ell * k0)):
            B[i, j], B[j, i] = value, -value
        B[5, 5], B[7, 7] = gamma, beta / tau_q
    else:
        raise ValueError(f"Unknown preset; choose one of {tuple(NAMES)}.")
    return System(A, B, NAMES[number])
