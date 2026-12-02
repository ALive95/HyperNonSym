"""Exact multiplier balances and sufficient componentwise absorption bounds."""

import sympy as s
from sympy.polys.matrices import DomainMatrix

from tools.symbolic import EPS, XI, clean, hermitian, zero


def multiplier_balance(system, term):
    """dot(Phi) + z*Gz = z*Rz, including the multiplier's actual weight."""
    K = term.kernel
    differentiated_factors = -(term.P * system.L).H * term.Q - term.P.H * term.Q * system.L
    derivative = hermitian(differentiated_factors)
    if not zero(derivative + system.L.H * K + K * system.L):
        raise AssertionError("Multiplier product-rule mismatch")
    recovered = clean(term.weight * term.recovery_matrix)
    remainder = clean(term.weight * derivative + recovered)
    return recovered, remainder


def frequency_bound(expression, regime, lower=False):
    """Termwise Laurent bounds for r=|xi| >=1 (high) or 0<r<=1 (low).

    Upper bounds use the triangle inequality. Lower bounds require nonnegative
    coefficients; terms which may tend to zero contribute zero. None means
    that this elementary bound is unavailable, not that the inequality fails.
    """
    r = s.Symbol("r", positive=True)
    expression = s.expand(s.simplify(expression.subs(XI, r)))
    bound = s.S.Zero
    for term in s.Add.make_args(expression):
        power = term.as_powers_dict().get(r, s.S.Zero)
        coefficient = s.simplify(term / r ** power)
        if coefficient.has(r) or power.is_real is not True:
            return None
        decays = power <= 0 if regime == "high" else power >= 0
        grows = power >= 0 if regime == "high" else power <= 0
        if lower:
            if coefficient.is_nonnegative is not True:
                return None
            if grows:
                bound += coefficient
        else:
            if not decays:
                return None
            bound += s.Abs(coefficient)
    return s.factor(bound)


def multiplier_groups(result):
    """Keep each extra functional with the multiplier whose terms it cancels."""
    groups = []
    for term in result.terms:
        if not term.auxiliary:
            groups.append([term])
        else:
            groups[-1].append(term)
    return groups


class CoupledRecoveryError(ValueError):
    """The new recovered components cannot be separated in the original coordinates."""


def split_recovered_norms(base, balances):
    """Keep the new part of a mixed square and charge its old part to the remainder."""
    n = base.rows
    available = base.copy()
    adjusted, transfers = [], []
    for step, (recovered, remainder) in enumerate(balances, 1):
        transfer = None
        if not zero(recovered - s.diag(*recovered.diagonal())):
            new = s.diag(*(int(available[j, j].is_positive is not True) for j in range(n)))
            old = s.eye(n) - new
            new_norm = clean(new * recovered * new)
            if not zero(new_norm - s.diag(*new_norm.diagonal())):
                raise CoupledRecoveryError(f"Step {step} couples components that have not yet been recovered.")
            # ||new + old||² >= ||new||²/2 - ||old||² for the recovered square.
            transfer = clean(old * recovered * old)
            recovered = new_norm / 2
            remainder = clean(remainder + transfer)
        adjusted.append((recovered, remainder))
        transfers.append(transfer)
        available += recovered
    return adjusted, transfers


def recovered_coordinates(result, balances, groups):
    """Use independent recovered linear forms as a basis, with their original weights."""
    n = result.system.n
    coordinate_steps = [(0, s.eye(n).row(j), result.system.Bs[j, j])
                        for j in range(n) if result.system.Bs[j, j] != 0]
    for step, group in enumerate(groups, 1):
        term = group[0]
        coordinate_steps.extend((step, row, term.weight) for row in
                                (term.Q.row(j) for j in range(term.Q.rows)) if not zero(row))
    if len(coordinate_steps) != n or result.exponent is None:
        raise ValueError("A recovered basis requires one independent linear form per component "
                         "and a computed decay exponent.")
    T = s.Matrix.vstack(*(row for _, row, _ in coordinate_steps))
    if not zero(T.subs(XI, -XI) - T.conjugate()):
        raise ValueError("The recovered linear forms do not have Fourier conjugate symmetry.")
    domain = DomainMatrix.from_Matrix(T).to_field()
    determinant = s.factor(domain.domain.to_sympy(domain.det()))
    coefficient = determinant / XI ** determinant.as_powers_dict().get(XI, s.S.Zero)
    if coefficient.has(XI) or coefficient.is_zero is not False:
        raise ValueError("The recovered basis determinant was not verified as a nonzero frequency monomial.")
    inverse = clean(domain.inv().to_Matrix())
    weights = [w for _, _, w in coordinate_steps]
    if any(w.is_positive is not True for w in weights):
        raise ValueError("The recovered basis contains a weight whose positivity could not be verified.")
    scale = XI ** ((-2 if result.regime == "high" else 2) * result.exponent)
    inverse_trace = sum(sum(s.conjugate(v) * v for v in inverse[:, j]) / w
                        for j, w in enumerate(weights))
    trace_bound = frequency_bound(inverse_trace * scale, result.regime)
    if trace_bound is None or trace_bound.is_positive is not True:
        raise ValueError("The inverse of the recovered basis could not be bounded at the decay scale.")
    recovered = [
        s.diag(*(w if owner == step else 0 for owner, _, w in coordinate_steps))
        for step in range(len(balances) + 1)
    ]
    for G, original in zip(recovered, [result.system.Bs, *(G for G, _ in balances)]):
        if not zero(T.H * G * T - original):
            raise ValueError("The recovered basis did not reproduce the original dissipation.")
    remainders = [clean(inverse.H * R * inverse) for _, R in balances]
    return recovered, remainders, coordinate_steps


def stepwise_absorption(result, balances, groups):
    """Bound each grouped remainder by small multiples of the recovered norms."""
    n = result.system.n
    base = result.system.Bs
    if not zero(base - s.diag(*base.diagonal())):
        raise ValueError("The stepwise inequalities require diagonal basic dissipation.")
    coordinates = None
    try:
        adjusted, transfers = split_recovered_norms(base, balances)
        recovered = [base, *(G for G, _ in adjusted)]
        remainders = [R for _, R in adjusted]
    except CoupledRecoveryError as error:
        try:
            recovered, remainders, coordinates = recovered_coordinates(result, balances, groups)
        except ValueError as basis_error:
            raise ValueError(f"{error} {basis_error}") from basis_error
        transfers = [None] * len(balances)
    weight = [s.factor(sum(G[j, j] for G in recovered)) for j in range(n)]
    perturbation = result.H - s.eye(n) / 2
    matrices = [*recovered, *remainders, perturbation]
    if any(w.is_positive is not True for w in weight):
        raise ValueError("The stepwise inequalities did not recover a positive norm for every component.")
    if any(not zero(M.subs(XI, -XI) - M.conjugate()) for M in matrices):
        raise ValueError("The stepwise inequalities require Fourier matrices with conjugate symmetry.")

    def upper(expression):
        bound = frequency_bound(expression, result.regime)
        if bound is None:
            raise ValueError("A remainder could not be bounded uniformly by the recovered norms.")
        return bound

    contributions = []
    for remainder in remainders:
        row = [upper(remainder[j, j] / weight[j]) for j in range(n)]
        for j in range(n):
            for k in range(j + 1, n):
                # |R_jk| / sqrt(w_j w_k) times the two weighted squares.
                bound = upper(remainder[j, k] / s.sqrt(weight[j] * weight[k]))
                row[j] += bound
                row[k] += bound
        contributions.append(row)

    # Bound all component coefficients by C epsilon^rho on 0 < epsilon < 1.
    monomials = {t for row in contributions for coefficient in row
                 for t in s.Add.make_args(s.expand(coefficient)) if t != 0}
    rho = min((t.as_powers_dict().get(EPS, s.S.Zero) for t in monomials), default=s.S.One)
    constants = [t.subs(EPS, 1) for t in monomials]
    if rho.is_positive is not True or any(
        c.is_nonnegative is not True or
        (t / EPS ** t.as_powers_dict().get(EPS, s.S.Zero)).has(EPS)
        for t, c in zip(monomials, constants)
    ):
        raise ValueError("Stepwise Young bounds did not give a positive power of epsilon.")
    energy = sum((upper(perturbation[j, k]) for j in range(n) for k in range(j, n)), s.S.Zero)
    if s.limit(energy, EPS, 0, dir="+") != 0:
        raise ValueError("The stepwise bounds did not verify smallness of the energy correction.")
    return {"weights": weight, "recovered": recovered, "contributions": contributions,
            "transfers": transfers, "coordinates": coordinates,
            "constant": s.Add(*constants), "power": rho}


def absorption_bounds(result, recovered):
    """A sufficient bound D >= (1-Theta) W and H close to I/2.

    For W=diag(g_i)>0, bound the norm of W^-1/2(D-W)W^-1/2 by
    the sum of the absolute values of its independent entries. This dominates
    every absolute row sum. The same argument bounds H-I/2 by Sigma.
    """
    n = result.system.n
    weights = list(clean(s.Matrix([[recovered[i, i] for i in range(n)]])))
    if any(weight.is_positive is not True for weight in weights):
        return None
    W = s.diag(*weights)
    theta = s.S.Zero
    sigma = s.S.Zero
    perturbation = clean(result.H - s.eye(n) / 2)
    for i in range(n):
        for j in range(i, n):
            normalized = s.simplify((result.D[i, j] - W[i, j]) / s.sqrt(weights[i] * weights[j]))
            entry_bound = frequency_bound(normalized, result.regime)
            energy_bound = frequency_bound(perturbation[i, j], result.regime)
            if entry_bound is None or energy_bound is None:
                return None
            theta += entry_bound
            sigma += energy_bound
    theta, sigma = s.factor(theta), s.factor(sigma)
    small = s.limit(theta, EPS, 0, dir="+") == 0 and s.limit(sigma, EPS, 0, dir="+") == 0
    scale, coercivity = None, None
    if result.exponent is not None:
        scale = XI ** ((-2 if result.regime == "high" else 2) * result.exponent)
        lower_bounds = [frequency_bound(weight / scale, result.regime, lower=True) for weight in weights]
        coercivity = (s.Min(*lower_bounds) if all(v is not None and v.is_positive is True for v in lower_bounds)
                      else None)
    return {"W": W, "weights": weights, "theta": theta, "sigma": sigma,
            "small": small, "scale": scale, "coercivity": coercivity}
