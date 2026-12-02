"""End-to-end input and background-process checks for the desktop interface."""

import multiprocessing as mp
from pathlib import Path
import queue
import tempfile
import unittest
from unittest.mock import patch

import sympy as s

from tools.gui_input import clipboard_rows, parameter_names, system_from_cells
from tools.gui_worker import generate_job, report_targets


class GuiInputTests(unittest.TestCase):
    def test_symbols_share_assumptions_and_values_across_cells(self):
        settings = {"a": {"value": "3/5", "assumption": "Positive"},
                    "damping": {"value": "", "assumption": "Positive"}}
        system = system_from_cells([["", "a"], ["a", "0"]], [["damping", "0"], ["0", "0"]], settings)
        self.assertEqual(system.A, s.Matrix([[0, s.Rational(3, 5)], [s.Rational(3, 5), 0]]))
        self.assertTrue(system.B[0, 0].is_positive)
        self.assertEqual(system.Bs.is_positive_semidefinite, True)

    def test_numeric_decimals_are_exact(self):
        system = system_from_cells([["0.1"]], [["2"]])
        self.assertEqual(system.A[0, 0], s.Rational(1, 10))

    def test_parameter_detection_and_symbolic_substitution(self):
        A, B = [["speed", "coupling"], ["coupling", "speed"]], [["1", "0"], ["0", "0"]]
        self.assertEqual(parameter_names(A, B), ["coupling", "speed"])
        system = system_from_cells(A, B, {"speed": {"value": "coupling"}})
        self.assertEqual(len(system.parameters), 1)

    def test_invalid_entries_identify_the_cell(self):
        with self.assertRaisesRegex(ValueError, "A, row 1, column 2"):
            system_from_cells([["0", "a+"] , ["0", "0"]], [["1", "0"], ["0", "0"]])
        with self.assertRaisesRegex(ValueError, "symmetric"):
            system_from_cells([["0", "1"], ["0", "0"]], [["1", "0"], ["0", "0"]])
        with self.assertRaisesRegex(ValueError, "marked Positive"):
            system_from_cells([["a"]], [["1"]], {"a": {"value": "-1", "assumption": "Positive"}})

    def test_clipboard_matrix_formats(self):
        expected = [["0", "a"], ["a", "0"]]
        for text in ("0\ta\na\t0", "0,a\na,0", "0 a\na 0"):
            self.assertEqual(clipboard_rows(text), expected)
        with self.assertRaisesRegex(ValueError, "same number"):
            clipboard_rows("0 a\n1")

    def test_output_filenames(self):
        self.assertEqual(report_targets("report.tex", "high"), [("high", Path("report"))])
        self.assertEqual(report_targets("report.tex", "both"), [("high", Path("report_high")), ("low", Path("report_low"))])


class GuiWorkerTests(unittest.TestCase):
    def test_skip_option_bypasses_verification_and_exponent_determinants(self):
        with tempfile.TemporaryDirectory() as directory:
            events = queue.Queue()
            job = {"A": [["0", "1", "0"], ["1", "0", "0"], ["0", "0", "2"]],
                   "B": [["1", "0", "1"], ["0", "0", "0"], ["-1", "0", "0"]],
                   "parameters": {}, "name": "Assumed Kalman", "check_kalman": False,
                   "output": str(Path(directory) / "assumed.tex"), "regime": "both", "staging": directory}
            with patch('tools.gui_worker.kalman_analysis', side_effect=AssertionError('Verification must be bypassed')), \
                 patch('tools.symbolic.kalman_analysis', side_effect=AssertionError('No implicit verification')), \
                 patch('tools.symbolic.gram_exponent', side_effect=AssertionError('No exponent determinants')):
                generate_job(job, events)
            messages = []
            while not events.empty():
                messages.append(events.get())
            self.assertEqual(messages[-1][0], 'done', messages[-1])
            for regime in ('high', 'low'):
                report = (Path(directory) / f'assumed_{regime}.md').read_text(encoding='utf-8')
                self.assertIn('not checked', report)
                self.assertIn('assumed, not established', report)
                self.assertNotIn('## Inhomogeneous Kalman check', report)
            self.assertIn('not computed', (Path(directory) / 'assumed_low.md').read_text(encoding='utf-8'))

    def test_background_generation_both_regimes(self):
        context = mp.get_context("spawn")
        with tempfile.TemporaryDirectory() as directory:
            events = context.Queue()
            job = {"A": [["0", "a"], ["a", "0"]], "B": [["1", "0"], ["0", "0"]],
                   "parameters": {"a": {"value": "2", "assumption": "Positive"}}, "name": "GUI test",
                   "output": str(Path(directory) / "report.tex"), "regime": "both", "staging": directory}
            process = context.Process(target=generate_job, args=(job, events))
            process.start()
            terminal = None
            try:
                while terminal is None:
                    event, payload = events.get(timeout=30)
                    if event in ("done", "error"):
                        terminal = (event, payload)
                process.join(timeout=5)
                self.assertEqual(process.exitcode, 0)
                self.assertEqual(terminal[0], "done", terminal[1])
                self.assertEqual(len(terminal[1]), 6)
                for regime in ("high", "low"):
                    text = (Path(directory) / f"report_{regime}.tex").read_text(encoding="utf-8")
                    self.assertIn("Final energy inequality", text)
                    self.assertIn("Appendix:", text)
            finally:
                if process.is_alive():
                    process.terminate()
                    process.join(timeout=5)
                process.close()
                events.close()

    def test_inequality_option_generates_the_timoshenko_report(self):
        with tempfile.TemporaryDirectory() as directory:
            events = queue.Queue()
            job = {"A": [["0", "-1", "0", "0"], ["-1", "0", "0", "0"],
                         ["0", "0", "0", "-a"], ["0", "0", "-a", "0"]],
                   "B": [["0", "0", "0", "1"], ["0", "0", "0", "0"],
                         ["0", "0", "0", "0"], ["-1", "0", "0", "b"]],
                   "parameters": {"a": {"value": "1", "assumption": "Positive"},
                                  "b": {"value": "", "assumption": "Positive"}},
                   "name": "Timoshenko", "output": str(Path(directory) / "report.tex"),
                   "regime": "high", "staging": directory, "inequalities": True}
            generate_job(job, events)
            messages = list(events.queue)
            self.assertEqual(messages[-1][0], "done", messages[-1])
            report = (Path(directory) / "report.tex").read_text(encoding="utf-8")
            system = r"\displaystyle \left\{\begin{aligned}"
            self.assertLess(report.index(system), report.index("Conventions and assumptions"))
            self.assertIn(r"&\partial_t u_{4} - \partial_x u_{3} - u_{1} + b u_{4} = 0", report)
            self.assertIn("Multiplier inequalities", report)
            self.assertIn(r"\textcolor{blue}", report)
            self.assertNotIn("simplified component equality", report)

    def test_failed_job_creates_no_report(self):
        with tempfile.TemporaryDirectory() as directory:
            events = queue.Queue()
            generate_job({"A": [["0"]], "B": [["0"]], "parameters": {}, "name": "No damping",
                          "output": str(Path(directory) / "report.tex"), "regime": "high", "staging": directory}, events)
            messages = []
            while not events.empty():
                messages.append(events.get())
            self.assertEqual(messages[-1][0], "error")
            self.assertEqual(list(Path(directory).glob("*.tex")), [])


if __name__ == "__main__":
    unittest.main()
