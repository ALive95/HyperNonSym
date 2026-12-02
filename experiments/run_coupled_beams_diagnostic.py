"""Diagnose the full-state obstruction without asserting physical non-decay."""
from pathlib import Path
import json
import sys

EXPERIMENTS = Path(__file__).resolve().parent
sys.path.insert(0, str(EXPERIMENTS.parent))
import sympy as s
from main import load_system, substitute
from tools.symbolic import XI, clean, kalman_analysis

raw = load_system(EXPERIMENTS / "inputs" / "coupled_timoshenko_constrained.json")
parameters = {str(p): p for p in raw.parameters}
c1,c2,c3,c4,k = [parameters[name] for name in ("c1","c2","c3","c4","k")]
constraint = s.Matrix([[-s.I*XI/c1,0,1/c2,0,s.I*XI/c3,0,-1/c4,0,XI**2/k]])
assert clean(constraint*raw.L) == s.zeros(1,9)

results = []
for d1 in (0,1):
    assignments = f"c1=1 c2=2 c3=3 c4=4 k=1 d1={d1} d2=1"
    system = substitute(raw, assignments.split())
    print(assignments, flush=True)
    kalman = kalman_analysis(system, progress=lambda message: print(message, flush=True))
    result = {"parameters": assignments, "kalman_rank_in_full_nine_state_space": kalman["rank"],
        "kalman_status_in_full_space": kalman["status"],
        "interpretation": "Compatibility reduction and boundary-mode analysis required; full-space failure does not establish failure of decay for physical states."}
    results.append(result)
    print(json.dumps(result, indent=2), flush=True)
destination = EXPERIMENTS / "output" / "coupled_beams_diagnostic.json"
destination.parent.mkdir(parents=True, exist_ok=True)
destination.write_text(json.dumps({"constraint_row": [str(v) for v in constraint],
    "constraint_is_conserved_symbolically": True, "cases":results}, indent=2)+"\n",encoding="utf-8")
