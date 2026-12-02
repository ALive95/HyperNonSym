"""Desktop interface for constructing Lyapunov functionals. Run: python gui.py"""

import multiprocessing as mp
import os
from pathlib import Path
import queue
import subprocess
import sys
import tempfile
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from tools.gui_input import ASSUMPTIONS, clipboard_rows, parameter_names
from tools.gui_worker import generate_job, report_targets
from tools.presets import NAMES, preset


ROOT = Path(__file__).resolve().parent


class MatrixGrid(ttk.LabelFrame):
    def __init__(self, master, name, changed):
        super().__init__(master, text="A (symmetric)" if name == "A" else name, padding=6)
        self.name, self.changed = name, changed
        self.variables = []
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        self.canvas = tk.Canvas(self, background="white", highlightthickness=0, height=260)
        self.canvas.grid(row=0, column=0, sticky="nsew")
        vertical = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        horizontal = ttk.Scrollbar(self, orient="horizontal", command=self.canvas.xview)
        vertical.grid(row=0, column=1, sticky="ns")
        horizontal.grid(row=1, column=0, sticky="ew")
        self.canvas.configure(yscrollcommand=vertical.set, xscrollcommand=horizontal.set)
        self.cells = ttk.Frame(self.canvas, padding=4)
        self.canvas.create_window(0, 0, window=self.cells, anchor="nw")
        self.cells.bind("<Configure>", lambda event: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        controls = ttk.Frame(self)
        controls.grid(row=2, column=0, columnspan=2, sticky="w", pady=(4, 0))
        ttk.Button(controls, text="Paste matrix", command=self.paste_matrix).pack(side="left")
        ttk.Button(controls, text="Clear", command=self.clear).pack(side="left", padx=6)
        if name == "A":
            ttk.Button(controls, text="Mirror upper triangle", command=self.mirror).pack(side="left")

    def values(self):
        return [[variable.get() for variable in row] for row in self.variables]

    def set_values(self, rows):
        for child in self.cells.winfo_children():
            child.destroy()
        size = len(rows)
        self.variables = [[tk.StringVar(value=str(value)) for value in row] for row in rows]
        for index in range(size):
            ttk.Label(self.cells, text=str(index + 1), anchor="center").grid(row=0, column=index+1, pady=(0, 5))
            ttk.Label(self.cells, text=str(index + 1)).grid(row=index+1, column=0, padx=(0, 8))
        for i, row in enumerate(self.variables):
            for j, variable in enumerate(row):
                entry = ttk.Entry(self.cells, textvariable=variable, width=10, justify="center")
                entry.grid(row=i+1, column=j+1, padx=2, pady=2, ipady=1)
                entry.bind("<Control-v>", lambda event, r=i, c=j: self.paste_cells(event, r, c))
                entry.bind("<MouseWheel>", lambda event: self.scroll(event))
                entry.bind("<Shift-MouseWheel>", lambda event: self.scroll(event, horizontal=True))
        self.canvas.xview_moveto(0)
        self.canvas.yview_moveto(0)

    def scroll(self, event, horizontal=False):
        view = self.canvas.xview_scroll if horizontal else self.canvas.yview_scroll
        view(-1 if event.delta > 0 else 1, "units")
        return "break"

    def paste_cells(self, event, row, column):
        try:
            text = self.clipboard_get()
            if not any(separator in text for separator in ("\t", "\n", ",")):
                return None  # Preserve the entry's normal single-cell paste.
            self._paste(text, row, column)
        except (tk.TclError, ValueError) as error:
            messagebox.showerror("Cannot paste matrix", str(error), parent=self)
        return "break"

    def _paste(self, text, row=0, column=0):
        rows = clipboard_rows(text)
        size = len(self.variables)
        if row + len(rows) > size or column + len(rows[0]) > size:
            raise ValueError("The pasted cells do not fit. Increase the system size first.")
        for i, values in enumerate(rows):
            for j, value in enumerate(values):
                self.variables[row+i][column+j].set(value)
        self.changed()

    def paste_matrix(self):
        try:
            self._paste(self.clipboard_get())
        except (tk.TclError, ValueError) as error:
            messagebox.showerror("Cannot paste matrix", str(error), parent=self)

    def clear(self):
        for row in self.variables:
            for variable in row:
                variable.set("0")
        self.changed()

    def mirror(self):
        for i in range(len(self.variables)):
            for j in range(i+1, len(self.variables)):
                self.variables[j][i].set(self.variables[i][j].get())
        self.changed()


class LyapunovApp(ttk.Frame):
    def __init__(self, master):
        super().__init__(master, padding=12)
        self.root = master
        self.worker = self.events = self.staging = None
        self.disabled_widgets = []
        self.exit_seen = False
        self.parameter_rows = {}
        self.results = []
        master.title("Lyapunov Functional Builder")
        width = min(1100, master.winfo_screenwidth() - 80)
        height = min(840, master.winfo_screenheight() - 80)
        master.geometry(f"{width}x{height}")
        master.minsize(min(800, width), min(580, height))
        master.protocol("WM_DELETE_WINDOW", self.close)
        self.pack(fill="both", expand=True)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)
        self._build()
        self.load_preset()
        self.root.after(120, self.poll)

    def _build(self):
        ttk.Label(self, text="Lyapunov Functional Builder", font=("Segoe UI", 16, "bold")).grid(row=0, column=0, sticky="w")
        ttk.Label(self, text="U_t + A U_x + B U = 0    ·    Exact symbolic computations and LaTeX reports",
                  font=("Segoe UI", 10)).grid(row=1, column=0, sticky="w", pady=(2, 8))
        self.inputs = ttk.Frame(self)
        self.inputs.grid(row=2, column=0, sticky="nsew")
        self.inputs.columnconfigure(0, weight=1)
        self.inputs.rowconfigure(1, weight=1)

        setup = ttk.LabelFrame(self.inputs, text="1. Define the system", padding=6)
        setup.grid(row=0, column=0, sticky="ew", pady=(0, 8))
        setup.columnconfigure(1, weight=1)
        self.preset_choice = tk.StringVar(value="Damped wave (2 x 2)")
        self.preset_options = {"Damped wave (2 x 2)": 0, **{name: number for number, name in NAMES.items()}}
        ttk.Label(setup, text="Start from").grid(row=0, column=0, sticky="w", padx=(0, 10))
        ttk.Combobox(setup, textvariable=self.preset_choice, values=list(self.preset_options), state="readonly").grid(row=0, column=1, sticky="ew")
        ttk.Button(setup, text="Load example", command=self.load_preset).grid(row=0, column=2, padx=(10, 0))
        self.name = tk.StringVar(value="Custom system")
        ttk.Label(setup, text="System name").grid(row=1, column=0, sticky="w", pady=(10, 0))
        ttk.Entry(setup, textvariable=self.name).grid(row=1, column=1, sticky="ew", pady=(10, 0))
        size_controls = ttk.Frame(setup)
        size_controls.grid(row=1, column=2, padx=(10, 0), pady=(10, 0))
        ttk.Label(size_controls, text="Size").pack(side="left", padx=(0, 6))
        self.size = tk.StringVar(value="2")
        ttk.Spinbox(size_controls, from_=1, to=30, width=4, textvariable=self.size).pack(side="left")
        ttk.Button(size_controls, text="Apply size", command=self.resize).pack(side="left", padx=(6, 0))

        notebook = ttk.Notebook(self.inputs)
        notebook.grid(row=1, column=0, sticky="nsew")
        matrix_tab = ttk.Frame(notebook, padding=6)
        matrix_tab.columnconfigure((0, 1), weight=1, uniform="matrices")
        matrix_tab.rowconfigure(1, weight=1)
        notebook.add(matrix_tab, text="  Matrix entries  ")
        ttk.Label(matrix_tab, text="Enter numbers, fractions, or letters:  2,  1/3,  a,  -b,  sqrt(2).  Blank cells mean zero.").grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 6))
        self.A = MatrixGrid(matrix_tab, "A", self.inputs_changed)
        self.B = MatrixGrid(matrix_tab, "B", self.inputs_changed)
        self.A.grid(row=1, column=0, sticky="nsew", padx=(0, 6))
        self.B.grid(row=1, column=1, sticky="nsew", padx=(6, 0))

        parameter_tab = ttk.Frame(notebook, padding=12)
        parameter_tab.columnconfigure(0, weight=1)
        parameter_tab.rowconfigure(2, weight=1)
        notebook.add(parameter_tab, text="  Parameters  ")
        ttk.Label(parameter_tab, text="Leave a value blank to keep its letter symbolic. Enter a number or expression to substitute it.").grid(row=0, column=0, sticky="w")
        ttk.Button(parameter_tab, text="Refresh parameters from matrices", command=self.refresh_parameters).grid(row=1, column=0, sticky="w", pady=10)
        parameter_canvas = tk.Canvas(parameter_tab, highlightthickness=0, height=240)
        parameter_canvas.grid(row=2, column=0, sticky="nsew")
        parameter_scroll = ttk.Scrollbar(parameter_tab, orient="vertical", command=parameter_canvas.yview)
        parameter_scroll.grid(row=2, column=1, sticky="ns")
        parameter_canvas.configure(yscrollcommand=parameter_scroll.set)
        self.parameter_frame = ttk.Frame(parameter_canvas, padding=4)
        parameter_canvas.create_window(0, 0, window=self.parameter_frame, anchor="nw")
        self.parameter_frame.bind("<Configure>", lambda event: parameter_canvas.configure(scrollregion=parameter_canvas.bbox("all")))

        output = ttk.LabelFrame(self.inputs, text="2. Generate the report", padding=6)
        output.grid(row=2, column=0, sticky="ew", pady=(8, 0))
        output.columnconfigure(3, weight=1)
        ttk.Label(output, text="Frequencies").grid(row=0, column=0, sticky="w", padx=(0, 10))
        self.regime = tk.StringVar(value="High frequencies")
        ttk.Combobox(output, textvariable=self.regime, values=("High frequencies", "Low frequencies", "Both"), state="readonly", width=22).grid(row=0, column=1, sticky="w")
        self.output = tk.StringVar(value=str(ROOT / "output" / "gui_report.tex"))
        ttk.Label(output, text="LaTeX file").grid(row=0, column=2, sticky="w", padx=(12, 8))
        ttk.Entry(output, textvariable=self.output).grid(row=0, column=3, sticky="ew")
        ttk.Button(output, text="Browse...", command=self.browse).grid(row=0, column=4, padx=(8, 0))
        output_options = ttk.Frame(output)
        output_options.grid(row=1, column=0, columnspan=5, sticky="ew", pady=(6, 0))
        self.check_kalman = tk.BooleanVar(value=True)
        ttk.Checkbutton(output_options, text="Verify Kalman condition", variable=self.check_kalman).pack(side="left", padx=(0, 18))
        self.inequalities = tk.BooleanVar(value=False)
        ttk.Checkbutton(output_options, text="Show stepwise inequalities", variable=self.inequalities).pack(side="left", padx=(0, 18))
        ttk.Label(output_options, text="Both saves _high.tex and _low.tex.").pack(side="left")

        actions = ttk.Frame(self)
        actions.grid(row=3, column=0, sticky="ew", pady=(8, 5))
        self.generate_button = ttk.Button(actions, text="Generate LaTeX", command=self.generate)
        self.generate_button.pack(side="left", ipady=2)
        self.cancel_button = ttk.Button(actions, text="Cancel", command=self.cancel, state="disabled")
        self.cancel_button.pack(side="left", padx=8, ipady=2)
        self.progress = ttk.Progressbar(actions, mode="indeterminate")
        self.progress.pack(side="left", fill="x", expand=True, padx=(12, 0))
        self.status = tk.StringVar(value="Ready.")
        ttk.Label(self, textvariable=self.status, wraplength=1000).grid(row=4, column=0, sticky="w", pady=(0, 8))
        result_bar = ttk.Frame(self)
        result_bar.grid(row=5, column=0, sticky="ew")
        result_bar.columnconfigure(0, weight=1)
        self.result_choice = ttk.Combobox(result_bar, state="disabled")
        self.result_choice.grid(row=0, column=0, sticky="ew")
        self.open_button = ttk.Button(result_bar, text="Open LaTeX", command=self.open_result, state="disabled")
        self.open_button.grid(row=0, column=1, padx=(8, 0))
        self.folder_button = ttk.Button(result_bar, text="Open folder", command=self.open_folder, state="disabled")
        self.folder_button.grid(row=0, column=2, padx=(8, 0))

    def inputs_changed(self):
        self.status.set("Matrix entries changed. Refresh the Parameters tab to edit symbolic values and assumptions.")

    def resize(self):
        try:
            size = int(self.size.get())
            if not 1 <= size <= 30:
                raise ValueError()
        except ValueError:
            messagebox.showerror("System size", "Choose an integer from 1 to 30.", parent=self.root)
            return False
        for grid in (self.A, self.B):
            old = grid.values()
            grid.set_values([[old[i][j] if i < len(old) and j < len(old) else "0" for j in range(size)] for i in range(size)])
        self.inputs_changed()
        return True

    def parameter_values(self):
        return {name: {"value": value.get(), "assumption": assumption.get()}
                for name, (value, assumption) in self.parameter_rows.items()}

    def refresh_parameters(self, defaults=None, show_error=True):
        previous = self.parameter_values() if defaults is None else defaults
        try:
            names = parameter_names(self.A.values(), self.B.values())
        except ValueError as error:
            if show_error:
                messagebox.showerror("Matrix entry", str(error), parent=self.root)
            return False
        for child in self.parameter_frame.winfo_children():
            child.destroy()
        self.parameter_rows = {}
        if not names:
            ttk.Label(self.parameter_frame, text="No symbolic parameters. Numeric matrices are ready to generate.").grid(row=0, column=0, sticky="w")
            return True
        for column, heading in enumerate(("Parameter", "Value (blank = symbolic)", "Assumption")):
            ttk.Label(self.parameter_frame, text=heading, font=("Segoe UI", 10, "bold")).grid(row=0, column=column, sticky="w", padx=(0, 24), pady=(0, 8))
        for row, name in enumerate(names, 1):
            setting = previous.get(name, {})
            value = tk.StringVar(value=setting.get("value", ""))
            assumption = tk.StringVar(value=setting.get("assumption", "Real"))
            self.parameter_rows[name] = (value, assumption)
            ttk.Label(self.parameter_frame, text=name).grid(row=row, column=0, sticky="w", pady=4)
            ttk.Entry(self.parameter_frame, textvariable=value, width=28).grid(row=row, column=1, padx=(0, 24), pady=4)
            ttk.Combobox(self.parameter_frame, textvariable=assumption, values=ASSUMPTIONS, state="readonly", width=16).grid(row=row, column=2, pady=4)
        return True

    def load_preset(self):
        number = self.preset_options[self.preset_choice.get()]
        if number:
            system = preset(number)
            A, B, name = system.A.tolist(), system.B.tolist(), system.name
            defaults = {str(symbol): {"value": "", "assumption": "Positive" if symbol.is_positive else "Nonzero" if symbol.is_nonzero else "Real"}
                        for symbol in system.parameters}
        else:
            A, B, name, defaults = [[0, 1], [1, 0]], [[1, 0], [0, 0]], "Damped wave", {}
        self.A.set_values(A)
        self.B.set_values(B)
        self.size.set(str(len(A)))
        self.name.set(name)
        self.refresh_parameters(defaults)
        self.status.set("Example loaded. Edit the matrices or parameter values, then generate the report.")

    def browse(self):
        current = Path(self.output.get()).expanduser()
        path = filedialog.asksaveasfilename(parent=self.root, title="Save LaTeX report", defaultextension=".tex",
                                           filetypes=[("LaTeX source", "*.tex")], initialdir=str(current.parent), initialfile=current.name)
        if path:
            self.output.set(path)

    def set_busy(self, busy):
        if busy:
            def disable(widget):
                if isinstance(widget, (ttk.Entry, ttk.Button, ttk.Combobox, ttk.Spinbox, ttk.Checkbutton)):
                    self.disabled_widgets.append((widget, "disabled" in widget.state()))
                    widget.state(["disabled"])
                for child in widget.winfo_children():
                    disable(child)
            disable(self.inputs)
            self.generate_button.state(["disabled"])
            self.cancel_button.state(["!disabled"])
            self.progress.start(12)
        else:
            for widget, was_disabled in self.disabled_widgets:
                if widget.winfo_exists() and not was_disabled:
                    widget.state(["!disabled"])
            self.disabled_widgets = []
            self.generate_button.state(["!disabled"])
            self.cancel_button.state(["disabled"])
            self.progress.stop()

    def generate(self):
        if self.worker is not None:
            return
        if self.size.get().strip() != str(len(self.A.variables)) and not self.resize():
            return
        text = self.output.get().strip()
        if not text:
            messagebox.showerror("Output file", "Choose a LaTeX output file.", parent=self.root)
            return
        try:
            output = Path(text).expanduser()
            if not output.is_absolute():
                output = ROOT / output
            output = output.resolve()
            regime = {"High frequencies": "high", "Low frequencies": "low", "Both": "both"}[self.regime.get()]
            self.targets = [Path(str(prefix) + extension) for part, prefix in report_targets(output, regime)
                            for extension in (".md", ".tex", ".json")]
            existing = [path.name for path in self.targets if path.exists()]
            if existing and not messagebox.askyesno("Replace reports?", "Replace these existing files?\n\n" + "\n".join(existing), parent=self.root):
                return
            output.parent.mkdir(parents=True, exist_ok=True)
            self.staging = tempfile.TemporaryDirectory(prefix=".lyapunov-", dir=output.parent)
            self.staging_parent = output.parent
            job = {"A": self.A.values(), "B": self.B.values(), "parameters": self.parameter_values(),
                   "name": self.name.get(), "regime": regime, "output": str(output), "staging": self.staging.name,
                   "check_kalman": self.check_kalman.get(), "inequalities": self.inequalities.get()}
            context = mp.get_context("spawn")
            self.events = context.Queue()
            self.worker = context.Process(target=generate_job, args=(job, self.events), daemon=True)
            self.exit_seen = False
            self.worker.start()
            self.set_busy(True)
            self.status.set("Starting the calculation...")
        except Exception as error:
            self.finish()
            messagebox.showerror("Cannot start calculation", str(error), parent=self.root)

    def poll(self):
        if self.events is not None:
            try:
                while True:
                    event, payload = self.events.get_nowait()
                    if event == "progress":
                        self.status.set(payload)
                    elif event == "done":
                        try:
                            expected = {path.name for path in self.targets}
                            if set(payload) != expected:
                                raise ValueError("The report files do not match the requested output.")
                            for target in self.targets:
                                os.replace(Path(self.staging.name) / target.name, target)
                            self.results = [path for path in self.targets if path.suffix == ".tex"]
                            self.result_choice.configure(values=[str(path) for path in self.results], state="readonly")
                            self.result_choice.current(0)
                            self.open_button.state(["!disabled"])
                            self.folder_button.state(["!disabled"])
                            self.status.set("Done. " + " and ".join(path.name for path in self.results) + " generated.")
                        except Exception as error:
                            self.status.set("Could not save the reports.")
                            messagebox.showerror("Saving reports", str(error), parent=self.root)
                        self.finish()
                        break
                    elif event == "error":
                        self.status.set("Could not generate the report. Your entries are unchanged.")
                        self.finish()
                        messagebox.showerror("Check the system", payload, parent=self.root)
                        break
            except queue.Empty:
                if self.worker is not None and self.worker.exitcode is not None:
                    if self.exit_seen:
                        self.status.set("The calculation process stopped unexpectedly. Your entries are unchanged.")
                        self.finish()
                    self.exit_seen = True
        self.root.after(120, self.poll)

    def finish(self):
        if self.worker is not None:
            if self.worker.pid is not None:
                self.worker.join(timeout=0.2)
                if self.worker.is_alive():
                    self.worker.terminate()
                    self.worker.join(timeout=0.5)
            self.worker.close()
            self.worker = None
        if self.events is not None:
            self.events.close()
            self.events = None
        if self.staging is not None:
            stage = Path(self.staging.name).resolve()
            if stage.parent != self.staging_parent.resolve() or not stage.name.startswith(".lyapunov-"):
                raise ValueError("Unexpected report staging directory.")
            self.staging.cleanup()
            self.staging = None
        self.set_busy(False)

    def cancel(self):
        if self.worker is not None:
            self.worker.terminate()
            self.finish()
            self.status.set("Calculation cancelled. Existing reports were kept.")

    def open_path(self, path):
        try:
            if sys.platform == "win32":
                os.startfile(str(path))
            else:
                subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(path)])
        except OSError as error:
            messagebox.showerror("Open file", str(error), parent=self.root)

    def open_result(self):
        path = Path(self.result_choice.get())
        if path.is_file():
            self.open_path(path)

    def open_folder(self):
        if self.results:
            self.open_path(self.results[0].parent)

    def close(self):
        self.cancel()
        self.root.destroy()


def main():
    mp.freeze_support()
    root = tk.Tk()
    style = ttk.Style(root)
    if "vista" in style.theme_names():
        style.theme_use("vista")
    style.configure("TLabel", font=("Segoe UI", 10))
    style.configure("TButton", font=("Segoe UI", 10))
    LyapunovApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
