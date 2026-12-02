"""Convert editable matrix cells and parameter rows into an exact system."""

import csv

import sympy as s

from main import parse_expression
from tools.symbolic import System


ASSUMPTIONS = ("Real", "Nonzero", "Positive")


def parse_cells(rows, name, namespace):
    result = []
    for i, row in enumerate(rows):
        parsed = []
        for j, cell in enumerate(row):
            try:
                value = parse_expression(str(cell).strip() or "0", namespace)
                if not isinstance(value, s.Expr) or value.is_real is False:
                    raise ValueError("Enter a real number or symbolic expression.")
                parsed.append(value)
            except Exception as error:
                raise ValueError(f"{name}, row {i+1}, column {j+1}: {error}") from error
        result.append(parsed)
    return s.Matrix(result)


def parameter_names(A, B):
    matrices = [parse_cells(rows, name, {}) for name, rows in (("A", A), ("B", B))]
    return sorted(str(symbol) for symbol in set().union(*(matrix.free_symbols for matrix in matrices)))


def system_from_cells(A, B, parameters=None, name="Custom system"):
    parameters = parameters or {}
    size = len(A)
    if not size or len(B) != size or any(len(row) != size for row in A + B):
        raise ValueError("A and B must be square matrices of the same size.")
    names = parameter_names(A, B)
    namespace = {}
    for symbol_name in names:
        assumption = parameters.get(symbol_name, {}).get("assumption", "Real")
        if assumption not in ASSUMPTIONS:
            raise ValueError(f"Unknown assumption for {symbol_name}: {assumption}")
        extra = {"positive": True} if assumption == "Positive" else {"nonzero": True} if assumption == "Nonzero" else {}
        namespace[symbol_name] = s.Symbol(symbol_name, real=True, **extra)
    matrices = [parse_cells(rows, matrix_name, namespace) for matrix_name, rows in (("A", A), ("B", B))]
    substitutions = {}
    for symbol_name in names:
        setting = parameters.get(symbol_name, {})
        text = str(setting.get("value", "")).strip()
        if not text:
            continue
        try:
            value = parse_expression(text, namespace)
            if not isinstance(value, s.Expr) or value.is_real is False:
                raise ValueError("Enter a real number or symbolic expression.")
        except Exception as error:
            raise ValueError(f"Value for {symbol_name}: {error}") from error
        assumption = setting.get("assumption", "Real")
        if assumption == "Positive" and value.is_positive is False:
            raise ValueError(f"{symbol_name} is marked Positive, but its value is {value}. Change the value or assumption.")
        if assumption == "Nonzero" and value.is_zero is True:
            raise ValueError(f"{symbol_name} is marked Nonzero. Change the value or assumption to use zero.")
        substitutions[namespace[symbol_name]] = value
    A, B = [matrix.subs(substitutions, simultaneous=True) for matrix in matrices]
    return System(A, B, name.strip() or "Custom system")


def clipboard_rows(text):
    """Accept tab-separated spreadsheet cells, CSV, or whitespace-separated rows."""
    text = text.strip()
    if not text:
        raise ValueError("The clipboard is empty.")
    if "\t" in text:
        rows = list(csv.reader(text.splitlines(), delimiter="\t"))
    elif "," in text:
        rows = list(csv.reader(text.splitlines()))
    else:
        rows = [line.split() for line in text.splitlines() if line.strip()]
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("The pasted matrix must have the same number of entries in each row.")
    return [[cell.strip() for cell in row] for row in rows]
