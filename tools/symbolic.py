"""Exact Fourier-space construction for U_t + A U_x + (Ba + Bs) U = 0.

All products use z* H z. Spatial integration by parts is encoded by
(i xi P)* = -i xi P.T, rather than by substitutions in scalar expressions.
Construction and positivity certification are deliberately separate operations.
"""

from collections import deque
from dataclasses import dataclass, field

import sympy as s
from sympy.polys.matrices import DomainMatrix


XI = s.Symbol("xi", real=True, nonzero=True)
EPS = s.Symbol("epsilon", positive=True)


def clean(matrix):
    def simplify_entry(entry):
        expression = s.cancel(s.expand(entry))
        # Dyadic epsilon weights become very high-degree polynomials after
        # clearing roots. Extract common factors without factoring that
        # polynomial: this keeps the same exact expression and cancellations.
        return s.factor_terms(expression) if expression.has(EPS) else s.factor(expression)
    return s.Matrix(matrix).applyfunc(simplify_entry)


def hermitian(matrix):
    return clean((matrix + matrix.H) / 2)


def cross(P, Q):
    """Hermitian matrix of Re((P z)* (Q z))."""
    return hermitian(P.H * Q)


def skew(matrix):
    return clean(matrix - matrix.T)


def zero(matrix):
    return all(s.cancel(e) == 0 for e in matrix)


def p(index):
    """An admissible sequence: p1=1, qk=2^-k, qk < pk-p(k-1) < q(k-1)."""
    return s.Rational(7, 4) - s.Rational(3, 2 ** (index + 1))


def conditions(matrix):
    """Independent equations, removing only factors known to be nonzero."""
    result = []
    for entry in matrix:
        numerator = s.fraction(s.cancel(entry))[0]
        if numerator == 0:
            continue
        _, factors = s.factor_list(numerator)
        equation = s.prod(factor ** power for factor, power in factors
                          if factor.is_nonzero is not True)
        equation = s.factor(equation)
        if equation == 1:
            return [s.Integer(1)]  # Impossible within the current assumptions.
        if equation.could_extract_minus_sign():
            equation = -equation
        if equation not in result:
            result.append(equation)
    return result


def solve_constant_m(C0, C1):
    """Solve C0 + m C1 = 0 entry by entry, with no state variables involved.

    The caller supplies the skew part of the bilinear derivative coefficient.
    A zero skew part is exactly the vanishing condition for the integrated
    one-derivative quadratic form (periodic or vanishing boundary terms).
    """
    C0, C1 = clean(C0), clean(C1)
    for a, b in zip(C0, C1):
        if b != 0:
            candidate = s.factor(-a / b)
            residual = clean(C0 + candidate * C1)
            if not zero(residual) or candidate.is_real is False:
                return None, conditions(residual)
            return candidate, []
    return (s.Integer(0), []) if zero(C0) else (None, conditions(C0))


def in_matrix_span(target, matrices):
    """Check the paper's scalar-coefficient matrix identity, not just row span."""
    basis = s.Matrix.hstack(*(m.reshape(m.rows * m.cols, 1) for m in matrices))
    try:
        coefficients, _ = basis.gauss_jordan_solve(
            target.reshape(target.rows * target.cols, 1))
    except ValueError:
        return False
    return zero(basis * coefficients - target.reshape(target.rows * target.cols, 1))


@dataclass
class System:
    A: s.Matrix
    B: s.Matrix
    name: str = "Custom system"
    warnings: list = field(default_factory=list)

    def __post_init__(self):
        self.A, self.B = clean(self.A), clean(self.B)
        if self.A.rows < 1 or self.A.rows != self.A.cols or self.B.shape != self.A.shape:
            raise ValueError("A and B must be nonempty square matrices of the same size.")
        if any(e.has(s.Float) for e in list(self.A) + list(self.B)):
            raise ValueError("Use exact integers or fractions, rather than floating-point entries.")
        if any(e.is_real is not True for e in list(self.A) + list(self.B)):
            raise ValueError("All matrix entries must be real; declare parameters real.")
        if not zero(self.A - self.A.T):
            raise ValueError("The paper requires A to be symmetric.")
        self.Bs = clean((self.B + self.B.T) / 2)
        self.Ba = clean((self.B - self.B.T) / 2)
        positive = self.Bs.is_positive_semidefinite
        if positive is False:
            raise ValueError("Bs must be positive semidefinite.")
        if positive is None:
            self.warnings.append("Bs >= 0 is an unresolved assumption on the parameters.")
        self.n = self.A.rows
        self.L = s.I * XI * self.A + self.B
        self.parameters = sorted(self.A.free_symbols | self.B.free_symbols, key=str)
        if self.parameters:
            self.warnings.append(
                "Symbolic ranks are generic in the parameters. Substitute exceptional parameter "
                "values and rerun; ranks and branch choices must be recomputed.")


@dataclass
class Node:
    word: tuple
    matrix: s.Matrix
    parent: object = None
    children: list = field(default_factory=list)
    route: str = "stop"
    ranks: tuple = ()
    previous: list = field(default_factory=list)
    inherited: int = 0
    discrepancy: int = 0
    recovered: int = 0
    index: int = 0
    mixed: dict = field(default_factory=dict)

    @property
    def name(self):
        return "Bs" + "".join(" " + letter for letter in self.word)


def select_tree(system, regime):
    """Section 4: breadth first, A before Ba, updating M after EVERY selection."""
    root = Node((), system.Bs)
    chosen, pending = [root], deque([root])
    M = system.Bs
    rank = M.rank()
    while pending and rank < system.n:
        node = pending.popleft()
        node.previous = [n.matrix for n in chosen]
        XA, XB = clean(node.matrix * system.A), clean(node.matrix * system.Ba)
        ra, rb = M.col_join(XA).rank(), M.col_join(XB).rank()
        rab = M.col_join(XA).col_join(XB).rank()
        node.ranks = (rank, ra, rb, rab)
        if ra == rank and rb == rank:
            continue
        if ra == rank:
            letters, node.route = ["Ba"], "right"
        elif rb == rank:
            letters, node.route = ["A"], "left"
        elif rab > ra:
            letters, node.route = ["A", "Ba"], "mixed"
        else:
            # For higher-rank Bs, Ba can add a proper subset of A's row space.
            letter = "Ba" if regime == "low" and rb == rab else "A"
            letters, node.route = [letter], "either"
        for letter in letters:
            child = Node(node.word + (letter,), XA if letter == "A" else XB, node)
            node.children.append(child)
            chosen.append(child)
            pending.append(child)
            M = M.col_join(child.matrix)
        rank = M.rank()
    return chosen, rank


def mixed_case_one(system, node):
    """Assumptions 5.3--5.5 and cancellation (5.14), without rank-one shortcuts."""
    X, A, Ba = node.matrix, system.A, system.Ba
    C0 = skew((X * A).T * (-X * Ba))
    C1 = skew((X * A).T * (X * Ba * A ** 2))
    m, residual = solve_constant_m(C0, C1)
    checks = {
        "5.3: XA^2 in preceding matrix span": in_matrix_span(X * A ** 2, node.previous),
        "5.3: XABa in preceding matrix span": in_matrix_span(X * A * Ba, node.previous),
        "5.4: constant real m": m is not None,
        "5.5: XBaABa in prescribed matrix span": in_matrix_span(
            X * Ba * A * Ba, node.previous + [X * Ba, X * Ba * A]),
    }
    cancellation = [] if m is None else conditions(skew((X - m * X * A ** 2).T * X * Ba * A))
    closure = in_matrix_span(X * Ba ** 2, node.previous + [X * Ba])
    return {"m": m, "checks": checks, "valid": all(checks.values()),
            "m_residual": residual, "cancellation": cancellation,
            "closure_5.13": closure, "cancelled": m is not None and not cancellation and closure}


def positive_rational_on(expression, lower, upper):
    """Exact strict positivity on [lower,infinity) or (0,upper]. No sampling.

    Numerator/denominator root counting is valid for rational numeric inputs.
    The low-frequency endpoint zero is excluded by stripping powers of xi.
    """
    numerator, denominator = s.fraction(s.cancel(expression))
    if numerator == 0:
        return False
    polys = []
    for expr in (numerator, denominator):
        try:
            poly = s.Poly(expr, XI, domain=s.QQ)
        except (s.PolynomialError, s.polys.polyerrors.CoercionFailed):
            return None
        if lower == 0:
            valuation = min(monomial[0] for monomial, coefficient in poly.terms())
            poly = s.Poly(poly.as_expr() / XI ** valuation, XI, domain=s.QQ)
        if poly.count_roots(lower, upper) != 0:
            return False
        polys.append(poly)
    sample = (s.S.One if upper == s.oo else upper) if lower == 0 else lower
    return polys[0].eval(sample) * polys[1].eval(sample) > 0


def gram_exponent(gram, regime):
    """lambda_min(G) ~ 1 / trace(G^-1), via exact rational valuations/degrees.

    Compute in the rational function field instead of expanding every principal
    cofactor separately. This preserves exact arithmetic for complex entries
    and Laurent powers of xi, while avoiding expression swell on larger Grams.
    """
    domain_gram = DomainMatrix.from_Matrix(gram).to_field()
    if domain_gram.det() == 0:
        return None
    trace_inverse = s.cancel(s.trace(domain_gram.inv().to_Matrix()))
    return max(s.S.Zero, s.Rational(rational_growth_order(trace_inverse, regime), 2))


def rational_growth_order(expression, regime):
    numerator, denominator = map(lambda e: s.Poly(e, XI), s.fraction(s.cancel(expression)))
    if regime == "high":
        return numerator.degree() - denominator.degree()
    return min(m[0] for m, _ in denominator.terms()) - min(m[0] for m, _ in numerator.terms())


def kalman_gram_exponent(blocks, regime):
    weighted_blocks = [block / XI ** k if regime == "high" else block
                       for k, block in enumerate(blocks)]
    rows = [block.row(j) for block in weighted_blocks for j in range(block.rows)
            if any(block[j, :])]
    n = blocks[0].cols
    if len(rows) == n:
        # When the nonzero observation rows form a square matrix X, the inverse
        # Gram trace is the sum of squares of X^-1. Its leading powers cannot cancel.
        stack = DomainMatrix.from_Matrix(s.Matrix.vstack(*rows)).to_field()
        if stack.det() == 0:
            return None
        return max(s.S.Zero, *(rational_growth_order(e, regime)
                              for e in stack.inv().to_Matrix() if e != 0))
    gram = clean(sum((block.H * block for block in weighted_blocks), s.zeros(n)))
    return gram_exponent(gram, regime)


def kalman_hypothesis():
    """An explicitly unverified hypothesis, containing no rank/determinant work."""
    return {"blocks": [], "rank": None, "status": "not_checked", "determinant": None}


def kalman_analysis(system, progress=None):
    def report(message):
        if progress is not None:
            progress(message)

    C = s.I * XI * system.A + system.Ba
    blocks, X, rank = [], system.Bs, 0
    last = None
    for k in range(system.n):
        blocks.append(X)
        report(f"Kalman order {k}/{system.n - 1}: computing the symbolic rank...")
        rank = s.Matrix.vstack(*blocks).rank()
        if rank == system.n:
            report(f"Kalman order {k}/{system.n - 1}: forming the Gram matrix (rank {rank})...")
            G = clean(sum((block.H * block for block in blocks), s.zeros(system.n)))
            report(f"Kalman order {k}/{system.n - 1}: computing and factoring its determinant...")
            det = s.factor(G.det(method="domain-ge"))
            report(f"Kalman order {k}/{system.n - 1}: checking nonzero real frequencies...")
            # A positive-coefficient polynomial certifies every real xi != 0.
            poly = s.Poly(det, XI)
            positive_coefficients = all(c.is_nonnegative is True for c in poly.all_coeffs())
            positive_term = any(c.is_positive is True and monomial[0] % 2 == 0
                                for monomial, c in poly.terms())
            even = all(monomial[0] % 2 == 0 for monomial, c in poly.terms())
            if even and positive_coefficients and positive_term:
                status = "verified"
            elif not system.parameters:
                positive = positive_rational_on(det, 0, s.oo)
                status = "conditional" if positive is None else "verified" if positive else "failed"
            else:
                status = "conditional"
            last = {"blocks": list(blocks), "rank": rank, "status": status, "determinant": det}
            if status == "verified":
                return last
        # A stack of smaller order can lose rank at a frequency even when a
        # higher-order stack recovers it. Only order n-1 can rule out all orders.
        if k < system.n - 1:
            report(f"Kalman order {k + 1}/{system.n - 1}: forming the next matrix product...")
            X = clean(X * C)
    return last or {"blocks": blocks, "rank": rank, "status": "failed", "determinant": s.S.Zero}


@dataclass
class Term:
    label: str
    P: s.Matrix
    Q: s.Matrix
    weight: s.Expr
    index: int
    auxiliary: bool = False

    @property
    def kernel(self):
        return cross(self.P, self.Q)

    @property
    def matrix(self):
        return clean(self.weight * self.kernel)

    @property
    def recovery_matrix(self):
        return s.zeros(self.P.cols) if self.auxiliary else clean(self.Q.H * self.Q)


@dataclass
class Construction:
    system: System
    regime: str
    nodes: list
    kalman: dict
    method: str = "tree"
    terms: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    exponent: object = None
    H: object = None
    D: object = None

    def finish(self):
        self.H = clean(s.eye(self.system.n) / 2 + sum(
            (term.matrix for term in self.terms), s.zeros(self.system.n)))
        self.D = clean(self.system.L.H * self.H + self.H * self.system.L)
        return self


def construct(system, regime="high", method="auto", kalman=None, check_kalman=True):
    if regime not in ("high", "low") or method not in ("auto", "kalman"):
        raise ValueError("Choose high/low and auto/kalman.")
    kalman = kalman if kalman is not None else kalman_analysis(system) if check_kalman else kalman_hypothesis()
    if kalman["status"] == "failed":
        raise ValueError("The inhomogeneous Kalman condition fails. No decay functional is asserted.")
    nodes, rank = select_tree(system, regime)
    result = Construction(system, regime, nodes, kalman)
    fallback = method == "kalman"
    for node in nodes:
        if node.route == "mixed":
            node.mixed = mixed_case_one(system, node)
            if regime == "low":
                result.notes.append("Mixed low-frequency branch: using (2.10), as required by Assumption 6.1.")
                fallback = True
            elif not node.mixed["valid"]:
                result.notes.append(
                    f"{node.name}: mixed Case 1 assumptions not all verified; using (2.9). "
                    "Case 2 is not implemented as a tree proof.")
                fallback = True
    if rank != system.n:
        fallback = True
        result.notes.append("Selected tree did not achieve full rank; using the Kalman construction.")
    if fallback:
        result.method = "kalman"
        blocks = kalman["blocks"]
        if not blocks:
            # The general candidate still needs these powers, but no rank,
            # Gram determinant, or exponent calculation is performed here.
            C = s.I * XI * system.A + system.Ba
            blocks = [system.Bs]
            for k in range(1, system.n):
                blocks.append(clean(blocks[-1] * C))
            kalman["blocks"] = blocks
            result.notes.append("Kalman verification was skipped. The general functional is constructed "
                                "under the Kalman hypothesis; its dissipation exponent is not computed.")
        for k in range(1, len(blocks)):
            weight = EPS ** p(k) * (XI ** (-2 * k) if regime == "high" else 1)
            result.terms.append(Term(f"Kalman {k}", blocks[k - 1], blocks[k], weight, k))
        if kalman["status"] != "not_checked":
            result.exponent = kalman_gram_exponent(blocks, regime)
        return result.finish()

    for node in nodes:
        if not node.children:
            continue
        X = node.matrix
        for child in node.children:
            child.inherited = node.inherited + node.discrepancy
            child.index = node.index + 1
            letter = child.word[-1]
            base = XI ** ((-2 if regime == "high" else 2) * child.inherited)
            if node.route == "mixed":
                info, m = node.mixed, node.mixed["m"]
                cancelled = info["cancelled"]
                child.discrepancy = 0 if cancelled else 1
                if letter == "Ba" and cancelled:
                    child.index += 1  # Remark 5.14: descendants inherit this shift.
                weight = EPS ** p(child.index) * base
                if letter == "A" or not cancelled:
                    weight /= XI ** 2
                child.recovered = child.inherited + (letter == "Ba" and not cancelled)
                Q = s.I * XI * child.matrix if letter == "A" else child.matrix
                result.terms.append(Term(child.name, X, Q, weight, child.index))
                result.terms.append(Term(child.name + " mixed-case auxiliary functional", X * system.A,
                                         X * system.Ba * system.A, m * weight, child.index, auxiliary=True))
            else:
                right_cancelled = False
                if regime == "high" and letter == "Ba":
                    K = cross(X, child.matrix)
                    derivative = clean(-s.I * system.A * K + s.I * K * system.A)
                    closure = in_matrix_span(X * system.Ba ** 2, node.previous + [child.matrix])
                    equations = conditions(derivative)
                    node.mixed = {"right_cancellation": equations, "closure_5.13": closure}
                    right_cancelled = zero(derivative) and closure
                child.discrepancy = (int(letter == "Ba" and not right_cancelled)
                                     if regime == "high" else int(letter == "A"))
                child.recovered = child.inherited + child.discrepancy
                weight = EPS ** p(child.index) * base
                if regime == "high" and not right_cancelled:
                    weight /= XI ** 2
                Q = s.I * XI * child.matrix if letter == "A" else child.matrix
                result.terms.append(Term(child.name, X, Q, weight, child.index))
    result.exponent = max(n.recovered for n in nodes)
    return result.finish()


def positive_matrix_on(matrix, lower, upper):
    """Sylvester's criterion with exact polynomial real-root counts."""
    for k in range(1, matrix.rows + 1):
        minor = matrix[:k, :k].det(method="domain-ge")
        if not positive_rational_on(minor, lower, upper):
            return False
    return True


def certify(result, attempts=8, max_threshold=64):
    """Search a finite set of rational weights and prove a uniform frequency bound.

    On success: I/4 < H < I and D > c*r(xi)*I, where r=xi^-2alpha
    in high frequencies and xi^2beta in low frequencies. Failure is inconclusive.
    """
    if result.system.parameters:
        return {"status": "not_attempted", "reason": "Substitute all parameters with exact numbers first."}
    if any(e.is_Rational is not True for e in list(result.system.A) + list(result.system.B)):
        return {"status": "not_attempted", "reason": "The exact root-count certificate currently requires rational matrix entries."}
    if result.kalman["status"] != "verified":
        return {"status": "not_attempted", "reason": "Kalman condition is not verified for all nonzero frequencies."}
    n, exponent = result.system.n, result.exponent
    scale = XI ** ((-2 if result.regime == "high" else 2) * exponent)
    denominator = s.ilcm(1, *(p(term.index).q for term in result.terms)) if result.terms else 1
    thresholds = [s.Integer(1)]
    if result.regime == "high":
        while thresholds[-1] < max_threshold:
            thresholds.append(thresholds[-1] * 2)
    for trial in range(1, attempts + 1):
        # epsilon is a perfect power, so every epsilon^pk is rational.
        epsilon = s.Rational(1, 2 ** trial) ** denominator
        H = clean(result.H.subs(EPS, epsilon))
        D = clean(result.D.subs(EPS, epsilon))
        for threshold in thresholds:
            lo, hi = (threshold, s.oo) if result.regime == "high" else (s.S.Zero, s.S.One)
            if not positive_matrix_on(H - s.eye(n) / 4, lo, hi):
                continue
            if not positive_matrix_on(s.eye(n) - H, lo, hi):
                continue
            if not positive_matrix_on(D, lo, hi):
                continue
            # Finding c is also a search; every successful inequality is exact.
            for power in range(1, 33):
                c = s.Rational(1, 2 ** power) * epsilon ** p(max((t.index for t in result.terms), default=1))
                if positive_matrix_on(clean(D - c * scale * s.eye(n)), lo, hi):
                    return {"status": "verified", "epsilon": epsilon, "c": c,
                            "lower": lo, "upper": hi, "exponent": exponent}
    return {"status": "inconclusive", "reason": "Finite coefficient/threshold search exhausted; this is not a disproof."}
