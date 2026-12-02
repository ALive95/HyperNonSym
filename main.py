"""Construct exact symbolic Lyapunov candidates and derivation reports."""

import argparse
import json
from pathlib import Path
import re

import sympy as s

from tools.presets import NAMES, preset
from tools.report import save_report
from tools.symbolic import System, certify, construct, kalman_analysis, kalman_hypothesis


def parse_expression(text, symbols):
    text = str(text)
    namespace = dict(symbols)
    namespace.update({"sqrt": s.sqrt, "Rational": s.Rational})
    for name in re.findall(r"\b[A-Za-z_]\w*\b", text):
        if name not in namespace:
            namespace[name] = s.Symbol(name, real=True)
    return s.sympify(text, locals=namespace, rational=True)


def load_system(path):
    """JSON expressions are trusted local SymPy input, like a Python script."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    parameters = {name: s.Symbol(name, **({"real": True} | assumptions))
                  for name, assumptions in data.get("parameters", {}).items()}
    matrices = [s.Matrix([[parse_expression(e, parameters) for e in row] for row in data[key]])
                for key in ("A", "B")]
    return System(*matrices, name=data.get("name", Path(path).stem))


def substitute(system, assignments):
    namespace = {str(symbol): symbol for symbol in system.parameters}
    replacements = {}
    for assignment in assignments:
        name, separator, value = assignment.partition("=")
        if not separator or name not in namespace:
            raise ValueError(f"Expected an existing parameter=value; received {assignment!r}.")
        if namespace[name] in replacements:
            raise ValueError(f"Parameter {name} was assigned twice.")
        replacements[namespace[name]] = parse_expression(value, namespace)
    return System(system.A.subs(replacements, simultaneous=True),
                  system.B.subs(replacements, simultaneous=True), system.name)


def interactive_system():
    print("Choose a preset:")
    for number, name in NAMES.items():
        print(f"  {number}. {name}")
    print("  0. Enter A and B manually")
    number = int(input("Preset: "))
    if number:
        return preset(number)
    n = int(input("Matrix size: "))
    matrices = []
    for name in ("A", "B"):
        print(f"Enter {name}, one row at a time, with entries separated by spaces:")
        rows = []
        for i in range(n):
            row = [parse_expression(e, {}) for e in input(f"Row {i + 1}: ").split()]
            if len(row) != n:
                raise ValueError(f"Each row must have {n} entries.")
            rows.append(row)
        matrices.append(s.Matrix(rows))
    return System(*matrices)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--preset", type=int, choices=NAMES)
    source.add_argument("--input", type=Path, help="JSON file with A, B and optional parameter assumptions")
    parser.add_argument("--regime", choices=("high", "low", "both"), default="both")
    parser.add_argument("--method", choices=("auto", "kalman"), default="auto")
    parser.add_argument("--skip-kalman", action="store_true", help="Construct under an assumed Kalman condition without verifying it")
    parser.add_argument("--substitute", nargs="+", default=[], metavar="PARAM=EXPR",
                        help="Simultaneous exact substitutions, applied before rebuilding trees")
    parser.add_argument("--output", type=Path, default=Path("output/analysis"), help="Report prefix")
    parser.add_argument("--certify", action="store_true", help="Search exact uniform positivity certificates (numeric parameters)")
    parser.add_argument("--inequalities", action="store_true",
                        help="Report stepwise Young inequalities when the recovered norms support them")
    args = parser.parse_args(argv)
    try:
        system = load_system(args.input) if args.input else preset(args.preset) if args.preset else interactive_system()
        if args.substitute:
            system = substitute(system, args.substitute)
        print(f"Analyzing {system.name} ({system.n} x {system.n})...", flush=True)
        kalman = kalman_hypothesis() if args.skip_kalman else kalman_analysis(system, progress=lambda message: print(message, flush=True))
        print(f"Inhomogeneous Kalman condition: {kalman['status'].replace('_', ' ')}", flush=True)
        for regime in (("high", "low") if args.regime == "both" else (args.regime,)):
            print(f"{regime}: constructing and simplifying the multipliers...", flush=True)
            result = construct(system, regime, args.method, kalman)
            certificate = certify(result) if args.certify else None
            print(f"{regime}: writing the derivation reports...", flush=True)
            paths = save_report(result, str(args.output) + "_" + regime, certificate,
                                inequalities=args.inequalities)
            print(f"{regime}: {result.method}, exponent {result.exponent if result.exponent is not None else 'not computed'}; "
                  f"certificate {certificate['status'] if certificate else 'not requested'}", flush=True)
            for path in paths:
                print(f"  {path.resolve()}")
        return 0
    except (ValueError, KeyError, TypeError, s.SympifyError, OSError) as error:
        parser.exit(2, f"Analysis failed: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
