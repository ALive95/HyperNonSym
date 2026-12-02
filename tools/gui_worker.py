"""Background process entry point. This module does not import Tkinter."""

from pathlib import Path

from tools.gui_input import system_from_cells
from tools.report import save_report
from tools.symbolic import construct, kalman_analysis, kalman_hypothesis


def report_targets(output, regime):
    path = Path(output).expanduser()
    if path.suffix.lower() != ".tex":
        path = Path(str(path) + ".tex")
    prefix = path.with_suffix("")
    regimes = ("high", "low") if regime == "both" else (regime,)
    if regime not in ("high", "low", "both"):
        raise ValueError("Choose high, low, or both frequency regimes.")
    return [(part, Path(str(prefix) + "_" + part) if regime == "both" else prefix) for part in regimes]


def generate_job(job, events):
    """Write complete reports into staging; the GUI publishes them on success."""
    try:
        events.put(("progress", "Reading matrices and parameters..."))
        system = system_from_cells(job["A"], job["B"], job["parameters"], job["name"])
        if job.get("check_kalman", True):
            events.put(("progress", "Checking the inhomogeneous Kalman condition..."))
            kalman = kalman_analysis(system, progress=lambda message: events.put(("progress", message)))
        else:
            events.put(("progress", "Kalman verification skipped; constructing under the Kalman hypothesis..."))
            kalman = kalman_hypothesis()
        if kalman["status"] == "failed":
            raise ValueError("The inhomogeneous Kalman condition fails for this system. No decay report can be generated.")
        inequalities = job.get("inequalities", False)
        files = []
        for regime, target in report_targets(job["output"], job["regime"]):
            events.put(("progress", f"Constructing the {regime}-frequency functional..."))
            result = construct(system, regime, kalman=kalman)
            events.put(("progress", f"Writing the {regime}-frequency LaTeX report..."))
            try:
                paths = save_report(result, Path(job["staging"]) / target.name, inequalities=inequalities)
            except ValueError as error:
                if not inequalities:
                    raise
                raise ValueError(f"{error}\n\nClear 'Show stepwise inequalities' to generate "
                                 "the standard report with component equalities.") from error
            files += [path.name for path in paths]
        events.put(("done", files))
    except Exception as error:
        events.put(("error", str(error) or type(error).__name__))
