"""Reproducible exploratory screening; results are not optimality certificates."""
from pathlib import Path
import argparse
import json
import sys
import time

EXPERIMENTS = Path(__file__).resolve().parent
sys.path.insert(0, str(EXPERIMENTS.parent))
import sympy as s
from main import load_system, substitute
from tools.symbolic import construct, kalman_analysis

CASES = {
    "resonator_equal": ("timoshenko_resonator", "a=1 g=1 omega=1 d=1"),
    "resonator_unequal": ("timoshenko_resonator", "a=2 g=1 omega=1 d=1"),
    "laminated_equal": ("laminated_cattaneo", "c1=1 c2=1 c3=1 g=1 h=1 d=1 t1=0 t2=1 t3=0"),
    "laminated_unequal": ("laminated_cattaneo", "c1=1 c2=2 c3=3 g=1 h=1 d=1 t1=0 t2=1 t3=0"),
    "laminated_first_equal": ("laminated_cattaneo", "c1=1 c2=1 c3=1 g=1 h=1 d=1 t1=1 t2=0 t3=0"),
    "laminated_first_unequal": ("laminated_cattaneo", "c1=1 c2=2 c3=3 g=1 h=1 d=1 t1=1 t2=0 t3=0"),
}

def run(name, build):
    file, parameters = CASES[name]
    system = substitute(load_system(EXPERIMENTS / "inputs" / (file + ".json")), parameters.split())
    start = time.monotonic()
    kalman = kalman_analysis(system, progress=lambda message: print(message, flush=True))
    data = {"case": name, "parameters": parameters, "kalman_status": kalman["status"],
            "kalman_rank": kalman["rank"], "kalman_order": len(kalman["blocks"])-1,
            "gram_determinant": str(kalman["determinant"])}
    lam = s.Symbol("lambda")
    data["characteristic_polynomial_of_L"] = str(s.factor(system.L.charpoly(lam).as_expr()))
    destination = EXPERIMENTS / "output" / (name + "_screening.json")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    if build and kalman["status"] == "verified":
        for regime in ("high", "low"):
            print("Constructing " + regime, flush=True)
            result = construct(system, regime, kalman=kalman)
            data[regime] = {"method": result.method, "construction_exponent_not_optimality": str(result.exponent),
                            "terms": len(result.terms)}
    data["seconds"] = round(time.monotonic()-start, 3)
    destination.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(data, indent=2), flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--construct", action="store_true")
    args = parser.parse_args()
    run(args.case, args.construct)
