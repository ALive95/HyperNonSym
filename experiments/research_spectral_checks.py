"""Exact local spectral expansions, plus explicitly exploratory numerical checks."""
from pathlib import Path
import json
import sys

EXPERIMENTS = Path(__file__).resolve().parent
sys.path.insert(0, str(EXPERIMENTS.parent))
import mpmath as mp
import sympy as s
from main import load_system, substitute
from tools.symbolic import XI, clean
from screen_research_candidates import CASES

def numeric_spectrum(system, frequency):
    mp.mp.dps = 65
    matrix = system.L.subs(XI, frequency)
    matrix = mp.matrix([[mp.mpc(str(s.re(v).evalf(70)), str(s.im(v).evalf(70)))
                         for v in row] for row in matrix.tolist()])
    values = mp.eig(matrix, left=False, right=False)
    return sorted(values, key=lambda v: mp.re(v))

out = {"note": "Spectral samples are exploratory; the series below uses exact rational symbolic coefficients."}

# Independently transcribe (2.3) before normalizing its energy. This checks
# both derivative signs and the non-derivative coupling in the JSON input.
laminated = load_system(EXPERIMENTS / "inputs" / "laminated_cattaneo.json")
symbols = {str(symbol): symbol for matrix in (laminated.A, laminated.B)
           for symbol in matrix.free_symbols}
c1, c2, c3, g, h, d, t1, t2, t3 = [symbols[key] for key in
    ("c1", "c2", "c3", "g", "h", "d", "t1", "t2", "t3")]
Araw, Braw = s.zeros(8), s.zeros(8)
for row, column, value in ((0,1,-1), (1,0,-c1**2),
    (2,3,-1), (3,2,-c2**2), (4,5,-1), (5,4,-c3**2),
    (1,6,g*t1), (3,6,g*t2), (5,6,g*t3),
    (6,1,g*t1), (6,3,g*t2), (6,5,g*t3), (6,7,h), (7,6,h)):
    Araw[row,column] = value
for row, column, value in ((0,3,-1), (0,5,-1), (3,0,c1**2),
                           (5,0,c1**2), (7,7,d)):
    Braw[row,column] = value
S = s.diag(c1,1,c2,1,c3,1,1,1)
assert clean(S*Araw*S.inv()-laminated.A) == s.zeros(8)
assert clean(S*Braw*S.inv()-laminated.B) == s.zeros(8)
assert laminated.A == laminated.A.T
assert laminated.Bs == s.diag(0,0,0,0,0,0,0,d)
out["laminated_equation_normalization"] = "verified symbolically against a separate transcription of (2.3)"
for name in ("resonator_equal", "resonator_unequal", "laminated_equal"):
    file, assignments = CASES[name]
    system = substitute(load_system(EXPERIMENTS / "inputs" / (file + ".json")), assignments.split())
    samples = {}
    for frequency in (s.Rational(1, 100), 10, 100, 1000):
        values = numeric_spectrum(system, frequency)
        samples[str(frequency)] = {"min_real_part": mp.nstr(mp.re(values[0]), 20),
                                   "corresponding_eigenvalue": mp.nstr(values[0], 20)}
    out[name] = {"samples": samples}
    print(name, samples, flush=True)

system = load_system(EXPERIMENTS / "inputs" / "timoshenko_resonator.json")
C = s.I * XI * system.A + system.Ba
row = s.eye(6)[4, :]
rows = [row]
for _ in range(5):
    rows.append(clean(rows[-1]*C))
O = s.Matrix.vstack(*rows)
out["resonator_observability_determinant"] = str(s.factor(O.det(method="domain-ge")))
print("resonator determinant", out["resonator_observability_determinant"], flush=True)

# For the laminated all-unit case expand a branch of eigenvalues of L
# as lambda=i/eta + b0+b1*eta+b2*eta**2, eta=1/xi.
file, assignments = CASES["laminated_equal"]
system = substitute(load_system(EXPERIMENTS / "inputs" / (file + ".json")), assignments.split())
lam, eta = s.symbols("lambda eta")
poly = system.L.charpoly(lam).as_expr()
b0, b1, b2 = s.symbols("b0 b1 b2")
expanded = s.Poly(s.expand(eta**8*poly.subs({XI: 1/eta, lam: s.I/eta+b0+b1*eta+b2*eta**2})), eta)
assert expanded.nth(0) == expanded.nth(1) == 0
leading = s.factor(expanded.nth(2))
solutions = []
for first in (s.I/2, -s.I/2):
    assert leading.subs(b0, first) == 0
    assert s.diff(leading, b0).subs(b0, first) != 0
    values = {b0: first}
    equations = []
    for variable in (b1, b2):
        for power in range(20):
            coefficient = s.factor(expanded.nth(power).subs(values))
            if coefficient.has(variable):
                choices = s.solve(coefficient, variable)
                assert len(choices) == 1
                values[variable] = choices[0]
                equations.append({"power": power, "equation": str(coefficient)})
                break
    for power in range(5):
        assert s.simplify(expanded.nth(power).subs(values)) == 0
    solutions.append({"coefficients": {str(k): str(v) for k,v in values.items()}, "coefficient_equations": equations})
out["laminated_high_frequency_branches"] = solutions
out["laminated_simple_root_polynomial"] = str(leading)
print("laminated series", solutions, flush=True)

def implicit_series(polynomial, variable, small, leading, unknowns, prefactor):
    expanded = s.Poly(s.expand(prefactor*polynomial.subs(variable, leading)), small)
    solved = {}
    equations = []
    last_power = None
    for unknown in unknowns:
        for power in range(expanded.degree()+1):
            coefficient = s.factor(expanded.nth(power).subs(solved))
            if coefficient.has(unknown):
                values = s.solve(coefficient, unknown)
                assert len(values) == 1
                solved[unknown] = values[0]
                assert s.diff(coefficient, unknown).subs(solved) != 0
                equations.append({"power": power, "equation": str(coefficient)})
                last_power = power
                break
        else:
            raise AssertionError("Undetermined series coefficient")
    assert all(s.simplify(expanded.nth(power).subs(solved)) == 0 for power in range(last_power+1))
    return {"coefficients": {str(k): str(v) for k,v in solved.items()}, "coefficient_equations": equations}

for name in ("resonator_equal", "resonator_unequal"):
    file, assignments = CASES[name]
    system = substitute(load_system(EXPERIMENTS / "inputs" / (file + ".json")), assignments.split())
    polynomial = system.L.charpoly(lam).as_expr()
    if name == "resonator_equal":
        series = s.I/eta + s.I/2 + b1*eta+b2*eta**2
        root_polynomial = s.Poly(s.expand(eta**6*polynomial.subs({XI:1/eta,lam:s.I/eta+b0})),eta).nth(2)
        assert root_polynomial.subs(b0,s.I/2) == 0
        assert s.diff(root_polynomial,b0).subs(b0,s.I/2) != 0
        out[name]["high_branch"] = implicit_series(polynomial.subs(XI,1/eta), lam, eta, series, [b1,b2], eta**6)
    else:
        b3,b4 = s.symbols("b3 b4")
        series = s.I/eta+b1*eta+b2*eta**2+b3*eta**3+b4*eta**4
        out[name]["high_branch"] = implicit_series(polynomial.subs(XI,1/eta), lam, eta, series, [b1,b2,b3,b4], eta**6)
    c3,c4,c5,c6 = s.symbols("b3_low b4_low b5_low b6_low")
    a = 1 if name == "resonator_equal" else 2
    low = s.I*a*eta**2+c3*eta**3+c4*eta**4+c5*eta**5+c6*eta**6
    root_polynomial = s.Poly(s.expand(polynomial.subs({XI:eta,lam:b0*eta**2})),eta).nth(4)
    assert root_polynomial.subs(b0,s.I*a) == 0
    assert s.diff(root_polynomial,b0).subs(b0,s.I*a) != 0
    out[name]["low_branch"] = implicit_series(polynomial.subs(XI,eta), lam, eta, low, [c3,c4,c5,c6], 1)
    print(name, "exact expansions", out[name]["high_branch"], out[name]["low_branch"], flush=True)
destination = EXPERIMENTS / "output" / "spectral_checks.json"
destination.parent.mkdir(parents=True, exist_ok=True)
destination.write_text(json.dumps(out, indent=2)+"\n", encoding="utf-8")
