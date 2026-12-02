"""Reports are rendered from the same matrices used for differentiation."""

import json
from pathlib import Path

import sympy as s

from tools.symbolic import EPS, XI, clean, zero
from tools.derivation import (absorption_bounds, frequency_bound, multiplier_balance,
                              multiplier_groups, stepwise_absorption)
from tools.tree_diagram import mermaid_tree, mermaid_words, tree_picture, word_latex


def equation(expression):
    return "$$\n" + s.latex(expression) + "\n$$"


def quadratic_terms(H):
    """Canonical real component terms; conjugates are never discarded."""
    terms = []
    for i in range(H.rows):
        if H[i, i] != 0:
            terms.append((H[i, i], rf"|z_{{{i + 1}}}|^2"))
        for j in range(i + 1, H.cols):
            real, imag = clean(s.Matrix([[s.re(H[i, j]), s.im(H[i, j])]]))
            pair = rf"\overline{{z_{{{i + 1}}}}}z_{{{j + 1}}}"
            if real != 0:
                terms.append((2 * real, r"\operatorname{Re}(" + pair + ")"))
            if imag != 0:
                terms.append((-2 * imag, r"\operatorname{Im}(" + pair + ")"))
    return terms


def quadratic_rows(H, latex=s.latex):
    rows = []
    for coefficient, body in quadratic_terms(H):
        negative = coefficient.could_extract_minus_sign()
        coefficient = -coefficient if negative else coefficient
        factor = latex(coefficient)
        if (coefficient if latex is s.latex else s.expand(coefficient)).is_Add:
            factor = r"\left(" + factor + r"\right)"
        sign = "-" if negative else "+" if rows else ""
        rows.append(sign + factor + body)
    return rows or ["0"]


def component_functional(H, name=r"\mathcal L", latex=s.latex):
    return ("$$\n\\begin{aligned}\n" + name + "={}&"
            + (r" \\ &{}" + "\n").join(quadratic_rows(H, latex)) + "\n\\end{aligned}\n$$")


def named_equation(name, expression):
    return "$$\n" + name + " = " + s.latex(expression) + "\n$$"


def matrix_products(result):
    """Actual selected products, plus products used by mixed assumptions."""
    words = [node.word for node in result.nodes if node.word]
    for node in result.nodes:
        if node.route == "mixed":
            words += [node.word + suffix for suffix in (("A", "A"), ("A", "Ba"),
                      ("Ba", "A"), ("Ba", "A", "A"), ("Ba", "A", "Ba"), ("Ba", "Ba"))]
    products = []
    seen = set()
    for word in words:
        if word in seen:
            continue
        seen.add(word)
        matrix = result.system.Bs
        for letter in word:
            matrix = matrix * (result.system.A if letter == "A" else result.system.Ba)
        products.append((word_latex(word), clean(matrix)))
    if result.method == "kalman":
        products += [(rf"B^s C^{{{k}}}", block) for k, block in enumerate(result.kalman["blocks"]) if k]
    return products


def display_products(products, size):
    # Small sparse matrices fit in pairs; larger products retain their font size.
    stride = 2 if size <= 4 else 1
    return ["$$\n" + r",\qquad ".join(name + "=" + s.latex(matrix) for name, matrix in products[i:i+stride])
            + "\n$$" for i in range(0, len(products), stride)]


def component_system(system):
    """Display the rows of U_t + A U_x + B U = 0 in physical variables."""
    rows = []
    for i in range(system.n):
        pieces = [rf"\partial_t u_{{{i + 1}}}"]
        for matrix, derivative in ((system.A, r"\partial_x "), (system.B, "")):
            for j, coefficient in enumerate(matrix.row(i), 1):
                if coefficient == 0:
                    continue
                negative = coefficient.could_extract_minus_sign()
                magnitude = -coefficient if negative else coefficient
                factor = "" if magnitude == 1 else s.latex(magnitude)
                if magnitude.is_Add:
                    factor = r"\left(" + factor + r"\right)"
                sign = " - " if negative else " + "
                coefficient_tex = factor + " " if factor else ""
                pieces.append(sign + coefficient_tex + derivative + rf"u_{{{j}}}")
        rows.append("&" + "".join(pieces) + " = 0")
    return ("$$\n" + r"\left\{\begin{aligned}" + "\n"
            + (r" \\" + "\n").join(rows) + "\n" + r"\end{aligned}\right." + "\n$$")


def balance_equation(index, recovered, remainder):
    lhs = rf"\frac{{d}}{{dt}}\Phi_{{{index}}}"
    if not zero(recovered):
        lhs += " + " + " ".join(quadratic_rows(recovered))
    rhs = (r" \\ &{}" + "\n").join(quadratic_rows(remainder))
    return "$$\n\\begin{aligned}\n" + lhs + " &= {}" + rhs + "\n\\end{aligned}\n$$"


def functional_factors(result, term, index):
    if result.method == "kalman":
        previous = "B^s" if term.index == 1 else rf"B^sC^{{{term.index - 1}}}"
        left, right = ("B^s", "B^sC") if index == 1 else ("X", "XC")
    else:
        word = tuple(token for token in term.label.split()[1:] if token in ("A", "Ba"))
        previous = word_latex(word[:-1])
        base = "B^s" if index == 1 else "X"
        if term.auxiliary:
            left, right = base + "A", base + "B^aA"
        else:
            left = base
            right = r"i\xi " + base + "A" if word[-1] == "A" else base + "B^a"
    return previous, left, right


def abstract_functional(result, term, index):
    """The matrix-word functional, with a local X for terms after the first."""
    previous, left, right = functional_factors(result, term, index)
    lines = [] if index == 1 else ["Here $X=" + previous + "$ is the preceding matrix.", ""]
    lines += ["Functional:", "",
              "$$\n" + rf"F_{{{index}}}=\operatorname{{Re}}\left\langle {left}U,\,{right}U\right\rangle,"
              + rf"\qquad \Phi_{{{index}}}=\left({s.latex(term.weight)}\right)F_{{{index}}}." + "\n$$"]
    return lines


def term_title(term):
    if not term.label.startswith("Bs"):
        return term.label
    word = tuple(token for token in term.label.split()[1:] if token in ("A", "Ba"))
    return "$" + word_latex(word) + "$" + (" mixed-case auxiliary functional" if term.auxiliary else "")


def weighted_square(row, weight, latex):
    variables = s.Matrix(s.symbols(f"z_1:{row.cols + 1}"))
    factor, form = s.factor_terms((row * variables)[0]).as_independent(*variables, as_Add=False)
    weight = weight * factor * factor.conjugate()
    coefficient = "" if weight == 1 else latex(weight)
    return coefficient + r"\left|" + s.latex(form) + r"\right|^2"


def recovered_squares(term, latex):
    """Write the weighted recovery as explicit squares of linear forms."""
    rows = (term.Q.row(j) for j in range(term.Q.rows))
    return " + ".join(weighted_square(row, term.weight, latex) for row in rows if not zero(row)) or "0"


def inequality_sections(result):
    groups = multiplier_groups(result)
    balances = []
    for group in groups:
        total = [s.zeros(result.system.n), s.zeros(result.system.n)]
        for term in group:
            for k, matrix in enumerate(multiplier_balance(result.system, term)):
                total[k] += matrix
        balances.append(tuple(clean(matrix) for matrix in total))
    G = result.system.Bs + sum((G for G, _ in balances), s.zeros(result.system.n))
    R = sum((R for _, R in balances), s.zeros(result.system.n))
    if not zero(G - R - result.D):
        raise AssertionError("Summed multiplier balances do not match the final energy derivative")
    bounds = stepwise_absorption(result, balances, groups)

    powers = sorted({term.weight.as_powers_dict().get(EPS, s.S.Zero)
                     for group in groups for term in group} - {s.S.Zero})
    exponent_names = {EPS ** p: EPS ** s.Symbol(f"m_{j}")
                      for j, p in enumerate(powers, 1)}

    def latex(expression):
        return s.latex(s.expand(expression).xreplace(exponent_names))

    lines = ["", "## Multiplier inequalities", "",
             (r"Work throughout on $|\xi|\geq1$." if result.regime == "high"
              else r"Work throughout on $0<|\xi|\leq1$."), ""]
    if powers:
        lines += [r"We write the weights using the exponents $m_j$ defined by",
                  "$$\n" + r",\qquad ".join(rf"m_{{{j}}}={s.latex(p)}"
                                              for j, p in enumerate(powers, 1)) + ".\n$$"]
    coordinates = bounds["coordinates"]
    if coordinates is not None:
        lines += ["The recovered linear forms give an invertible change of Fourier coordinates. "
                  "We apply Young's inequality in those coordinates and display the squares "
                  "in the original components.", ""]
    lines += [r"Blue marks terms controlled by previously recovered norms. Orange marks terms "
              r"controlled by later steps. These terms are absorbed in the sum.", "",
              r"For each mixed product we apply Young's inequality with the two recovered weights. "
              r"A common upper bound for the resulting coefficients is $\kappa$.",
              r"$$\kappa=\left(" + s.latex(bounds["constant"]) + r"\right)\epsilon^{\rho}"
              + r",\qquad \rho=" + s.latex(bounds["power"]) + r".$$",
              "", "### Basic energy", "",
              r"With $E=\tfrac12|z|^2$, the basic energy estimate reads",
              r"$$\frac{d}{dt}E+" + " ".join(quadratic_rows(result.system.Bs, latex)) + r"\leq0.$$"]
    calculations = []
    weights = bounds["weights"]
    if coordinates is None:
        norms = [norm.lstrip("+") for norm in quadratic_rows(s.diag(*weights), latex)]
    else:
        norms = [weighted_square(row, weight, latex) for _, row, weight in coordinates]
    counts = [0] * len(norms)
    for i, (group, row, transfer) in enumerate(zip(groups, bounds["contributions"], bounds["transfers"]), 1):
        recovered = bounds["recovered"][i]
        name = rf"\Phi_{{{i}}}"
        lines += ["", f"### Term {i}: {term_title(group[0])}", ""]
        previous = functional_factors(result, group[0], i)[0]
        if i > 1:
            lines += ["Here $X=" + previous + "$ is the preceding matrix."]
        for term in group:
            _, left, right = functional_factors(result, term, i)
            label = "Extra functional" if term.auxiliary else "Functional"
            lines += [label + r" $\operatorname{Re}\langle " + left + r"U,\,"
                      + right + r"U\rangle$ with weight $" + latex(term.weight) + "$.", ""]
            suffix = r",\mathrm{extra}" if term.auxiliary else ""
            calculations += ["", f"#### Term {i}: {term_title(term)}", ""]
            calculations += display_products([(rf"P_{{{i}{suffix}}}", term.P),
                                              (rf"Q_{{{i}{suffix}}}", term.Q),
                                              (rf"K_{{{i}{suffix}}}", term.kernel)], result.system.n)
        H = sum((term.matrix for term in group), s.zeros(result.system.n))
        lines += [component_functional(H, name, latex)]
        if transfer is not None:
            kept = " ".join(quadratic_rows(recovered, latex))
            lost = " ".join(quadratic_rows(transfer, latex))
            lines += ["Young's inequality separates the new component from the components recovered earlier.",
                      r"$$" + recovered_squares(group[0], latex) + r"\geq " + kept
                      + r"-\textcolor{blue}{\left(" + lost + r"\right)}.$$"]
        rhs = []
        for j, coefficient in enumerate(row):
            if coefficient == 0:
                continue
            counts[j] += 1
            piece = r"\kappa " + norms[j]
            steps = [k for k, W in enumerate(bounds["recovered"]) if W[j, j] != 0]
            color = "blue" if max(steps) < i else "orange" if min(steps) > i else None
            rhs.append(r"\textcolor{" + color + "}{" + piece + "}" if color else piece)
        lhs = r"\frac{d}{dt}" + name
        if coordinates is not None:
            step_norms = [norm for norm, (owner, _, _) in zip(norms, coordinates) if owner == i]
            if step_norms:
                lhs += " + " + " + ".join(step_norms)
        elif not zero(recovered):
            lhs += " + " + " ".join(quadratic_rows(recovered, latex))
        if len(rhs) > (1 if coordinates is not None else 3):
            per_line = 1 if coordinates is not None else 2
            rhs_rows = [" + ".join(rhs[j:j + per_line]) for j in range(0, len(rhs), per_line)]
            lines += ["$$\n" + r"\begin{aligned}&" + lhs + r"\\&\quad\leq "
                      + (r"\\&\qquad+").join(rhs_rows) + r".\end{aligned}" + "\n$$"]
        else:
            lines += [r"$$" + lhs + r"\leq " + (" + ".join(rhs) or "0") + ".$$"]

    summed = [(rf"(1-{num if num > 1 else ''}\kappa)" if num else "") + norm
              for num, norm in zip(counts, norms)]
    total_derivative = r"\frac{d}{dt}\mathcal L"
    per_line = 1 if coordinates is not None else 2
    sum_lines = [" + ".join(summed[j:j + per_line]) for j in range(0, len(summed), per_line)]
    half_norms = [" + ".join(norms[j:j + per_line]) for j in range(0, len(norms), per_line)]
    lines += ["", "## Final energy inequality", "",
              r"Define $\mathcal L=E+\sum_i\Phi_i$. Adding the basic energy and multiplier inequalities gives",
              "$$\n" + r"\begin{aligned}" + total_derivative + "&+"
              + (r"\\&+").join(sum_lines) + r"\leq0.\end{aligned}" + "\n$$",
              r"The energy correction tends uniformly to zero relative to $|z|^2$ "
              r"as $\epsilon\to0^+$. Choose $\epsilon$ sufficiently small to bound "
              r"the correction by $|z|^2/4$ and ensure $"
              + str(max(counts)) + r"\kappa\leq 1/2$. Then",
              r"$$\tfrac14|z|^2\leq\mathcal L\leq\tfrac34|z|^2,$$",
              "$$\n" + r"\boxed{\frac{d}{dt}\mathcal L+\frac12\left(\begin{aligned}&"
              + (r"\\&+").join(half_norms) + r"\end{aligned}\right)\leq0.}" + "\n$$"]
    if result.exponent is not None:
        scale = XI ** ((-2 if result.regime == "high" else 2) * result.exponent)
        frequency_factor = r"\," + s.latex(scale) if scale != 1 else ""
        if coordinates is not None:
            lines += [r"Let $T$ map the state to the recovered linear forms and let $W$ be the "
                      r"diagonal matrix of their weights. Every Laurent power in the scaled trace below "
                      r"is bounded by one in this frequency regime. With $M$ the sum of the absolute "
                      r"values of its Laurent coefficients, we obtain",
                      r"$$" + s.latex(scale) + r"\operatorname{tr}\big(T^{-1}W^{-1}(T^{-1})^*\big)"
                      + r"\leq M.$$",
                      r"Taking $\lambda_0=1/(2M)$ gives the uniform bound"]
        else:
            lower = [frequency_bound(w / scale, result.regime, lower=True) for w in weights]
            if not all(v is not None and v.is_positive is True for v in lower):
                return lines, calculations
            lines += [r"Taking $\lambda_0=\tfrac12\min\left\{" + ", ".join(dict.fromkeys(map(latex, lower)))
                      + r"\right\}$ gives the uniform bound"]
        lines += [r"$$\frac{d}{dt}\mathcal L+\lambda_0" + frequency_factor + r"\mathcal L\leq0.$$"]
    return lines, calculations


def final_estimate(result, recovered, remainder, certificate):
    lines = ["", "## Final energy inequality", "",
             (r"Work throughout on $|\xi|\geq1$." if result.regime == "high"
              else r"Work throughout on $0<|\xi|\leq1$."), "",
             r"Adding the multiplier equalities to the derivative of $|z|^2/2$ gives", "",
             r"$$\frac{d}{dt}\mathcal L + z^*Gz = z^*\mathcal Rz,$$",
             named_equation("G", recovered), named_equation(r"\mathcal R", remainder),
             "In components, the combined equality is", balance_equation(r"\mathcal L", recovered, remainder)
             .replace(r"\Phi_{\mathcal L}", r"\mathcal L")]
    bounds = absorption_bounds(result, recovered)
    if bounds is not None:
        lines += ["", r"Set $W=\operatorname{diag}(g_1,\ldots,g_n)$, with", "",
                  named_equation(r"(g_1,\ldots,g_n)", s.Matrix([bounds["weights"]])),
                  r"For each off-diagonal term, Young's inequality gives", "",
                  r"$$2|D_{ij}|\,|z_i|\,|z_j|"
                  r"\leq\frac{|D_{ij}|}{\sqrt{g_i g_j}}\left(g_i|z_i|^2+g_j|z_j|^2\right).$$",
                  r"The triangle inequality, together with the frequency regime, therefore yields", "",
                  r"$$|z^*(D-W)z|\leq\Theta\,z^*Wz,$$",
                  named_equation(r"\Theta", bounds["theta"])]
        if bounds["small"]:
            lines += [r"For fixed admissible system parameters, $\Theta$ and the relative energy correction "
                      r"tend uniformly to zero as $\epsilon\to0^+$. Choose $0<\epsilon<1$ sufficiently "
                      r"small that $\Theta\leq1/2$ and the energy correction is bounded by $|z|^2/4$. Then"]
        else:
            lines += [r"If $\Theta\leq1/2$ and the energy correction is bounded by $|z|^2/4$ throughout "
                      r"the frequency regime, we obtain"]
        dissipation = " ".join(quadratic_rows(bounds["W"] / 2))
        lines += [r"$$\tfrac14|z|^2\leq\mathcal L\leq\tfrac34|z|^2,$$",
                  "$$\n" + r"\boxed{\frac{d}{dt}\mathcal L + " + dissipation + r"\leq0.}" + "\n$$"]
        if bounds["coercivity"] is not None:
            lines += ["", named_equation(r"\lambda_0", bounds["coercivity"]),
                      r"Since $z^*Wz\geq\lambda_0\," + s.latex(bounds["scale"]) + r"|z|^2$ and $\mathcal L\leq|z|^2$,", "",
                      "$$\n" + r"\boxed{\frac{d}{dt}\mathcal L + \frac{\lambda_0}{2}\,"
                      + s.latex(bounds["scale"]) + r"\mathcal L\leq0.}" + "\n$$"]
    elif certificate and certificate["status"] == "verified":
        from tools.symbolic import XI
        scale = s.latex(XI ** ((-2 if result.regime == "high" else 2) * result.exponent))
        interval = (rf"$|\xi|\geq {s.latex(certificate['lower'])}$" if result.regime == "high"
                    else r"$0<|\xi|\leq1$")
        lines += ["The following coefficient bounds hold on " + interval + "."]
        lines += ["", r"For $\epsilon=" + s.latex(certificate["epsilon"]) + r"$, the exact bounds are", "",
                  r"$$\tfrac14 I\prec H\prec I,\qquad D\succ " + s.latex(certificate["c"]) + r"\," + scale + r"I,$$",
                  r"$$\boxed{\frac{d}{dt}\mathcal L+" + s.latex(certificate["c"]) + r"\," + scale + r"\mathcal L\leq0.}$$"]
    else:
        lines += ["", r"To absorb the remainder, it suffices to establish $\mathcal R\preceq\eta G$ "
                  r"with $0\leq\eta<1$. Under this condition the final inequality is", "",
                  r"$$\boxed{\frac{d}{dt}\mathcal L+(1-\eta)z^*Gz\leq0.}$$"]
    return lines


def generate_report(result, certificate=None, *, inequalities=False):
    sys = result.system
    lines = [f"# {sys.name}: {result.regime} frequencies", "",
             r"The system in physical variables, with $U=(u_1,\ldots,u_n)^{\mathsf T}$, is",
             component_system(sys), "",
             f"Construction: **{result.method}**. Inhomogeneous Kalman condition: "
             f"**{result.kalman['status'].replace('_', ' ')}**. Dissipation exponent: "
             f"**{result.exponent if result.exponent is not None else 'not computed'}**.", "",
             "## Conventions and assumptions", "",
             r"Write $z=\widehat U(\xi)$, $L=i\xi A+B$, and $z_t=-Lz$. "
             r"Every functional is $\mathcal L=z^*Hz$; $^*$ denotes conjugate transpose. "
             r"In the abstract functionals below, $U$ denotes the same Fourier amplitude $z$. "
             r"The physical-space interpretation assumes periodic functions or vanishing boundary terms.", "",
             r"Parameters and matrices are real, and $0<\epsilon<1$.", ""]
    lines += ["- " + note for note in sys.warnings]
    parameter_conditions = [s.latex(parameter) + (">0" if parameter.is_positive else r"\ne0")
                            for parameter in sys.parameters if parameter.is_nonzero is True]
    if parameter_conditions:
        lines += ["", "Parameter assumptions: $" + r",\quad ".join(parameter_conditions) + "$."]
    lines += ["", "## System matrices", ""]
    lines += display_products([("A", sys.A), (r"B^s", sys.Bs), (r"B^a", sys.Ba)], sys.n)
    lines += ["", "## Matrix products used in the construction", "",
              "The selected nodes and all matrix words used by the mixed-case assumptions and multipliers are:", ""]
    lines += display_products(matrix_products(result), sys.n)
    if result.kalman["status"] != "not_checked":
        lines += ["", "## Inhomogeneous Kalman check", "",
                  r"With $C=i\xi A+B^a$, stack $M_K=[B^s; B^sC;\ldots;B^sC^K]$. "
                  r"Its Gram determinant is nonzero exactly when this stack has full column rank.", "",
                  f"Order K: {len(result.kalman['blocks']) - 1}. Generic rank: {result.kalman['rank']}.",
                  equation(result.kalman["determinant"])]
    if result.kalman["status"] == "conditional":
        lines += ["The remaining condition is that this determinant is positive for every real "
                  "nonzero frequency, for the chosen parameters. Generic rank alone does not prove it."]
    lines += ["", "## Selected tree", "",
              "The stack is updated after each node expansion, in breadth-first order with A first.", "",
              mermaid_tree(result.nodes), "",
              r"Left branches multiply by $A$; right branches multiply by $B^a$.", ""]
    if result.method == "kalman":
        lines += ["This is the selected matrix-word tree. The functional below uses the general "
                  "Kalman construction because a tree assumption is unresolved or the Kalman method was requested.", ""]
    lines += [
              r"Ranks are listed in the order $(M, M_A, M_{B^a}, M_{AB^a})$.", "",
              "| Node | Route | Ranks | Inherited loss | Recovered loss |",
              "| --- | --- | --- | --- | --- |"]
    for node in result.nodes:
        loss = (str(node.inherited), str(node.recovered)) if result.method == "tree" else ("n/a", "n/a")
        lines.append(f"| ${word_latex(node.word)}$ | {node.route} | {node.ranks or '-'} | {loss[0]} | {loss[1]} |")
    checks = ["- " + note for note in result.notes]
    if result.kalman["status"] == "not_checked":
        checks += ["Kalman verification was disabled. The inhomogeneous Kalman condition is "
                   "assumed, not established by this report. No observability ranks, Gram "
                   "determinants, or frequency-root checks were computed for that condition.", ""]
    for node in result.nodes:
        if not node.mixed:
            continue
        checks += ["", f"#### Node ${word_latex(node.word)}$", ""]
        info = node.mixed
        if "checks" in info:
            labels = {
                "5.3: XA^2 in preceding matrix span": r"Assumption 5.3: $XA^2$ in the preceding matrix span",
                "5.3: XABa in preceding matrix span": r"Assumption 5.3: $XAB^a$ in the preceding matrix span",
                "5.4: constant real m": r"Assumption 5.4: a constant real $m$ exists",
                "5.5: XBaABa in prescribed matrix span": r"Assumption 5.5: $XB^aAB^a$ in the prescribed matrix span",
            }
            checks += [f"- {labels.get(label, label)}: {'verified' if valid else 'unverified'}."
                      for label, valid in info["checks"].items()]
            if info["m"] is not None:
                checks += ["", f"The state-independent coefficient is $m = {s.latex(info['m'])}$.", ""]
            if info["m_residual"]:
                checks += ["Residual equations for the mixed coefficient:"]
                checks += [equation(s.Eq(e, 0, evaluate=False)) for e in info["m_residual"]]
            if info["m"] is not None:
                checks += ["Cancellation equation (5.14) requires all the following equations:"]
                checks += ([equation(s.Eq(e, 0, evaluate=False)) for e in info["cancellation"]]
                          or ["The derivative coefficient vanishes identically."])
                checks += ["", f"- Closure equation (5.13): {'verified' if info['closure_5.13'] else 'unverified'}.",
                          f"- Cancellation used: {'yes' if info['cancelled'] and result.method == 'tree' else 'no'}."]
        else:
            checks += ["Right-path derivative cancellation requires:"]
            checks += ([equation(s.Eq(e, 0, evaluate=False)) for e in info["right_cancellation"]]
                      or ["The derivative coefficient vanishes identically."])
    checks += ["", "To apply a parameter relation, substitute it into the input and rerun the whole construction. "
              "Equations equal to 1 = 0 indicate that no cancellation is possible under the current assumptions.",
              ""]
    if inequalities:
        estimates, calculations = inequality_sections(result)
        lines += estimates
        lines += ["", "## Appendix: algebraic checks and multiplier calculations", "",
                  "### Paper assumptions and cancellation checks", ""] + checks
        lines += ["### Multiplier matrices", ""] + calculations
        return "\n".join(lines)
    notation = [r"For each term, $F_i=\operatorname{Re}((P_i z)^*(Q_i z))=z^*K_i z$, "
              r"$K_i=(P_i^*Q_i+Q_i^*P_i)/2$, and $\Phi_i=w_iF_i$. All equalities below include "
              r"the actual weight $w_i$.", ""]
    lines += ["", "## Multipliers and their differentiated identities", ""]
    calculations = []
    recovered_total = sys.Bs.copy()
    remainder_total = s.zeros(sys.n)
    for i, term in enumerate(result.terms, 1):
        K = term.kernel
        recovered, remainder = multiplier_balance(sys, term)
        recovered_total += recovered
        remainder_total += remainder
        title = term_title(term)
        lines += ["", f"### Term {i}: {title}", ""]
        lines += abstract_functional(result, term, i)
        lines += [component_functional(term.matrix, rf"\Phi_{{{i}}}"),
                  "The simplified component equality is", balance_equation(i, recovered, remainder)]
        calculations += ["", f"#### Term {i}: {title}", ""]
        calculations += display_products([(rf"P_{{{i}}}", term.P), (rf"Q_{{{i}}}", term.Q)], sys.n)
        calculations += [named_equation(rf"w_{{{i}}}", term.weight), named_equation(rf"K_{{{i}}}", K)]
        if term.auxiliary:
            calculations += ["Differentiating both factors of the mixed-case auxiliary functional gives", "",
                      "$$\n" + rf"\frac{{d}}{{dt}}\Phi_{{{i}}}"
                      + rf"=-w_{{{i}}}\operatorname{{Re}}\!\left["
                      + rf"(P_{{{i}}}Lz)^*(Q_{{{i}}}z)+(P_{{{i}}}z)^*(Q_{{{i}}}Lz)\right]." + "\n$$"]
        else:
            calculations += [r"Differentiating both factors gives", "",
                      "$$\n" + rf"\frac{{d}}{{dt}}\Phi_{{{i}}}+w_{{{i}}}\|Q_{{{i}}}z\|^2"
                      + rf"=-w_{{{i}}}\operatorname{{Re}}\!\left["
                      + rf"\big((P_{{{i}}}L-Q_{{{i}}})z\big)^*(Q_{{{i}}}z)"
                      + rf"+(P_{{{i}}}z)^*(Q_{{{i}}}Lz)\right]." + "\n$$"]
    recovered_total, remainder_total = clean(recovered_total), clean(remainder_total)
    if not zero(recovered_total - remainder_total - result.D):
        raise AssertionError("Summed multiplier balances do not match the final energy derivative")
    lines += ["", "## Complete functional and exact derivative", "",
              r"$$\mathcal L=\tfrac12|z|^2+\sum_i\Phi_i=z^*Hz,"
              r"\qquad\frac{d}{dt}\mathcal L+z^*Dz=0.$$"]
    lines += [named_equation("H", result.H), named_equation("D=L^*H+HL", result.D)]
    lines += ["", "The same functional in components:", component_functional(result.H)]
    lines += final_estimate(result, recovered_total, remainder_total, certificate)
    lines += ["", "## Appendix: algebraic checks and multiplier calculations", "",
              "### Matrix notation and weights", ""] + notation
    lines += [r"We use $p_k=7/4-3/2^{k+1}$ and $q_k=2^{-k}$, so the strict admissibility "
              r"inequalities of Definition 4.2 hold for $k\geq2$.", "",
              "### Paper assumptions and cancellation checks", ""] + checks
    lines += ["### Multiplier matrices and product-rule calculations", ""] + calculations
    return "\n".join(lines)


def markdown_to_tex(markdown):
    """The report uses a small controlled Markdown subset; preserve all math."""
    output = [r"\documentclass[10pt]{article}", r"\usepackage[a4paper,margin=15mm]{geometry}",
              r"\usepackage{amsmath,amssymb,graphicx}", r"\allowdisplaybreaks",
              r"\newsavebox{\reportmath}",
              r"\setlength{\parindent}{0pt}", r"\begin{document}"]
    if r"\textcolor{" in markdown:
        output.insert(3, r"\usepackage{xcolor}")
    in_math = False
    math_lines = []
    in_list = False
    in_tree = False
    tree_lines = []
    table_rows = []

    def fit_box(content):
        return [r"\par\nopagebreak[4]\smallskip\nopagebreak[4]", r"\sbox{\reportmath}{" + content + "}",
                r"\noindent\makebox[\linewidth][c]{\ifdim\wd\reportmath>\linewidth"
                r"\resizebox{\linewidth}{!}{\usebox{\reportmath}}\else\usebox{\reportmath}\fi}",
                r"\par\smallskip"]

    def display_math(content):
        return fit_box(r"$\displaystyle " + content + "$")

    def display_table(rows):
        cells = [[cell.strip() for cell in row.strip().strip("|").split("|")] for row in rows]
        cells = [row for row in cells if not all(set(cell) <= set("-:") for cell in row)]
        lines = [r"\begin{tabular}{@{}" + "l" * len(cells[0]) + r"@{}}", r"\hline"]
        for index, row in enumerate(cells):
            lines.append(" & ".join(tex_inline(cell) for cell in row) + r" \\")
            if index == 0:
                lines.append(r"\hline")
        lines.extend([r"\hline", r"\end{tabular}"])
        return fit_box("\n".join(lines))

    for line in markdown.splitlines():
        if table_rows and not line.startswith("|"):
            output.extend(display_table(table_rows))
            table_rows = []
        if in_list and not line.startswith("- "):
            output.append(r"\end{itemize}")
            in_list = False
        if line == "```mermaid":
            in_tree = True
        elif in_tree:
            if line == "```":
                output.extend(fit_box(tree_picture(mermaid_words(tree_lines))))
                in_tree = False
                tree_lines = []
            else:
                tree_lines.append(line)
        elif line == "$$":
            if in_math:
                output.extend(display_math("\n".join(math_lines)))
                math_lines = []
            in_math = not in_math
        elif in_math:
            math_lines.append(line)
        elif line.startswith("$$") and line.endswith("$$"):
            output.extend(display_math(line[2:-2]))
        elif line.startswith("#### "):
            output.append(r"\subsubsection*{" + tex_inline(line[5:]) + "}")
        elif line.startswith("### "):
            output.append(r"\subsection*{" + tex_inline(line[4:]) + "}")
        elif line.startswith("## Appendix:"):
            output.extend([r"\clearpage", r"\appendix", r"\section*{" + tex_inline(line[3:]) + "}"])
        elif line.startswith("## "):
            output.append(r"\section*{" + tex_inline(line[3:]) + "}")
        elif line.startswith("# "):
            output.append(r"\section*{" + tex_inline(line[2:]) + "}")
        elif line.startswith("- "):
            if not in_list:
                output.append(r"\begin{itemize}")
                in_list = True
            output.append(r"\item " + tex_inline(line[2:]))
        elif line.startswith("|"):
            table_rows.append(line)
        else:
            output.append(tex_inline(line))
    if in_list:
        output.append(r"\end{itemize}")
    if table_rows:
        output.extend(display_table(table_rows))
    output.append(r"\end{document}")
    return "\n".join(output) + "\n"


def tex_inline(text):
    """Escape prose while preserving the generated inline mathematics."""
    return "$".join(tex_text(piece) if i % 2 == 0 else piece
                    for i, piece in enumerate(text.replace("**", "").split("$")))


def tex_text(text):
    escaped = {"\\": r"\textbackslash{}", "_": r"\_", "%": r"\%", "&": r"\&", "#": r"\#",
               "{": r"\{", "}": r"\}", "^": r"\textasciicircum{}", "~": r"\textasciitilde{}"}
    return "".join(escaped.get(character, character) for character in text)


def save_report(result, prefix, certificate=None, *, inequalities=False):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    markdown = generate_report(result, certificate, inequalities=inequalities)
    paths = [Path(str(prefix) + extension) for extension in (".md", ".tex", ".json")]
    paths[0].write_text(markdown, encoding="utf-8")
    paths[1].write_text(markdown_to_tex(markdown), encoding="utf-8")
    payload = {"name": result.system.name, "regime": result.regime, "method": result.method,
               "kalman_status": result.kalman["status"], "exponent": str(result.exponent) if result.exponent is not None else None,
               "H": [[str(e) for e in row] for row in result.H.tolist()],
               "D": [[str(e) for e in row] for row in result.D.tolist()],
               "certificate": certificate, "notes": result.notes + result.system.warnings}
    paths[2].write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")
    return paths
