# Building Lyapunov Functionals Algorithmically

The command-line tool now constructs multipliers, differentiates them using the
PDE, simplifies the exact identities, discovers cancellation conditions, and
exports Markdown, LaTeX and JSON reports. It implements the tree construction
from **NonSym.pdf**, with a general Kalman fallback when the supported tree
assumptions do not apply.

The equation is

```text
U_t + A U_x + B U = 0,     A = A.T,
Bs = (B + B.T)/2 >= 0,     Ba = (B - B.T)/2.
```

The symbolic engine works in Fourier space. With `z = Fourier(U)` and
`L = i*xi*A+B`, it constructs a Hermitian matrix `H` and computes exactly

```text
functional = z* H z,
d/dt(functional) + z* D z = 0,     D = L* H + H L.
```

Here `*` means conjugate transpose. This representation preserves the signs of
integration by parts and distinguishes spatial derivatives from scalar factors.

## Desktop GUI

Run `python gui.py`, or double-click `run_gui.bat` on Windows. The GUI uses
Tkinter, included with the standard Windows Python installer, and the same
SymPy calculation engine as the CLI.

1. Choose a size (1 to 30) and click **Apply size**, or load an example.
2. Enter A and B using numbers, fractions, or letters. Blank cells mean zero.
   **Mirror upper triangle** copies A's upper triangle to its lower triangle.
   You can also paste tab-separated, CSV, or whitespace-separated matrix rows.
3. In **Parameters**, click **Refresh parameters from matrices**. Leave values
   blank to keep symbols, or enter values such as `2` or `3/5`. Choose Real,
   Nonzero, or Positive assumptions as appropriate. Presets retain their assumptions.
4. Select high, low, or both frequency regimes and choose a `.tex` output file.
   For a report with weighted Young bounds, select **Show stepwise inequalities**.
   Click **Generate LaTeX**. The report opens with the component equations.

**Verify Kalman condition** can be switched off to construct under the Kalman
hypothesis without the potentially expensive frequency-dependent rank and Gram
determinant check. The report records that the condition was not checked.
The tree still performs its own smaller rank decisions. General Kalman fallback
multipliers still require matrix powers; their exponent is left uncomputed when
verification is skipped. With verification on, progress names the current order
and distinguishes rank computation, Gram construction, and determinant/root checks.
Cancel remains available during these calculations.

Both frequencies produces `_high.tex` and `_low.tex`; each report also has
Markdown and JSON companions. **Open LaTeX** uses your default editor.
Calculations run in a separate process and can be cancelled. Existing files
are replaced only after a successful calculation and an overwrite confirmation.
Symbolic computations can be expensive as the system size grows.

## Command line

Requires Python 3.9+ and SymPy:

```bash
python -m pip install -r requirements.txt
python main.py --preset 2
```

This writes `output/analysis_high.{md,tex,json}` and
`output/analysis_low.{md,tex,json}`. Reports include the selected nodes, every rank
decision, a diagram of the selected tree, verified and unresolved assumptions,
multiplier matrices, their simplified derivatives, the complete component functional, and the dissipation
matrix. The `.tex` files are standalone documents; PDF compilation is optional.
Each weighted multiplier is displayed as a derivative plus recovered terms equal
to the explicit remainder. The report ends with the summed balance and a final
energy inequality, including sufficient absorption conditions when available.
The main derivation shows the abstract functional and component equality;
paper assumptions, P/Q/K matrices, and product-rule details appear in an appendix.
The tree is a Mermaid diagram in Markdown and a native vector drawing in LaTeX,
with A branches on the left and Ba branches on the right. No TikZ package is needed.

Examples:

```bash
# Symbolic Timoshenko analysis and equal-wave-speed specialization
python main.py --preset 2 --output output/timoshenko
python main.py --preset 2 --substitute a=1 --regime high --output output/equal_speed

# Memory-system cancellation c^2+d^2=1, with exact rational parameters
python main.py --preset 3 --substitute c=3/5 d=4/5 --regime high --certify

# Numeric mixed branch: search and verify an explicit epsilon and decay bound
python main.py --preset 1 --substitute a=2 b=1 --regime high --certify

# Custom matrices and both frequency regimes
python main.py --input examples/damped_wave.json --certify

# Stepwise inequalities for equal-speed Timoshenko at high frequencies
python main.py --preset 2 --substitute a=1 --regime high --inequalities --output output/timoshenko_inequalities

# Force the general construction (2.9)-(2.10)
python main.py --preset 5 --method kalman

# Assume the Kalman condition and skip its verification
python main.py --preset 3 --skip-kalman

# Interactive preset selection or manual matrix entry
python main.py
```

Substitutions are simultaneous. The tool substitutes into the input matrices and
recomputes ranks, branches and cancellations. It never treats a generic symbolic
rank as valid for every specialization.

The optional inequality report groups each multiplier with its extra functional
before applying weighted Young estimates. It can split off previously recovered
components from mixed squares or use an invertible basis of recovered linear
forms. It checks the resulting bounds on the selected frequency regime.

## Presets

| Number | System | Parameters |
| --- | --- | --- |
| 1 | 3x3 cancellation example, Section 9.1 | real nonzero `a,b` |
| 2 | Timoshenko, Section 9.2 | positive `a,b` |
| 3 | Timoshenko with memory, Section 9.3 | positive `c,d`; damping fixed to 1 |
| 4 | Original repository's Timoshenko-Cattaneo example | positive `c,d,k` |
| 5 | Sugimoto, Example 2.8 | positive `a,omega,Omega,damping` |
| 6 | Two transport equations, Section 2.2.1 | real nonzero `a,b` |
| 7 | Bresse-Cattaneo, Said-Houari and Hamadouche, system (2.2) | positive `a,ell,k0,m,tau_q,beta,gamma` |

Presets 1-3 use the signs of the matrices displayed in the paper. Some signs
differ from the old presets. Cancellation conditions are recovered automatically:
`a^2=b^2`, `a^2=1` (equivalently `a=1` under positivity), and `c^2+d^2=1`.
The high-frequency dissipation exponent decreases from 1 to 0 on these branches.

Preset 7 uses the energy variables
`(v,u,z,y,phi,eta,theta,sqrt(tau_q)*q)`. Rescaling the last component makes
the transport matrix symmetric while preserving the paper's energy. `ell` is
the paper's `l`, and `tau_q` is its Cattaneo relaxation time. See
[the Bresse-Cattaneo example](docs/BRESSE_CATTANEO.md) for the equations,
normalization and numerical runs. It appears automatically in the GUI's example
menu after restarting the application.

```powershell
# An exact numerical first experiment (all seven parameters equal to 1)
python main.py --preset 7 --substitute a=1 ell=1 k0=1 m=1 tau_q=1 beta=1 gamma=1 --output output/bresse_cattaneo_unit

# Keep all seven physical parameters symbolic
python main.py --preset 7 --output output/bresse_cattaneo_symbolic
```

## Custom input

```json
{
  "name": "My system",
  "parameters": {"a": {"positive": true}},
  "A": [[0, "a"], ["a", 0]],
  "B": [[1, 0], [0, 0]]
}
```

Use exact integers, fractions such as `"3/5"`, and real symbolic expressions.
Undeclared parameter names are real by default. A nonsymmetric `A` or an
indefinite `Bs` is rejected. Unresolved symbolic positive semidefiniteness is
reported as an assumption. Expression files use SymPy parsing and should be
treated as trusted local code.

## Construction versus proof

The algebraic differentiation is exact. A generated candidate by itself is not
a positivity certificate.

- The tree is explored breadth first, A before Ba, updating the selected stack
  after each expansion. Low frequencies prefer Ba in the either-path case.
- Mixed high-frequency **Case 1** checks Assumptions 5.3-5.5 as actual
  scalar-coefficient matrix identities. The coefficient `m` is solved from a
  matrix identity valid for every solution, never from a ratio involving `U`.
- Cancellations (5.14) and right-path cancellations are checked after integration
  by parts, using the skew part of the derivative coefficient. Closure (5.13)
  is checked before changing weights. The shifted epsilon index is propagated
  to descendants as required by Remark 5.14.
- Unverified mixed Case 1 assumptions, mixed Case 2, and mixed low-frequency
  branches use the general Kalman construction. Mixed Case 2 has no dedicated
  tree implementation yet.
- The inhomogeneous Kalman condition is checked for **all nonzero real
  frequencies** when polynomial signs or exact numeric root counts permit it.
  Otherwise its status remains conditional. Failure of a lower-order stack
  triggers additional powers through order n-1 before rejecting a system.
- `--certify`, for rational numeric matrices, searches rational epsilon values
  and proves `I/4 < H < I` and `D > c*r(xi)*I` over an entire frequency interval.
  It uses Sylvester's criterion and exact polynomial root counts, not sampling.
  The low-frequency interval is `0 < |xi| <= 1`; the high-frequency threshold
  is reported explicitly and may exceed 1.
- The coefficient search is finite. An inconclusive search is not a disproof.
  Symbolic parameter families do not receive an automatic numeric certificate.

The reported exponent belongs to this construction. It need not be optimal.
In particular, the general Kalman fallback can be substantially less sharp than
the improved tree construction. For a bound with high-frequency exponent alpha,
the L2 decay using H^s data is `(1+t)^(-s/(2*alpha))`; alpha=0 gives exponential
decay. In low frequencies the one-dimensional L1-to-L2 rate for beta>0 is
`(1+t)^(-1/(4*beta))`.

## Verification and source layout

```bash
python -m unittest discover -s tests -v
```

The regressions cover the paper's cancellations, independent chain-rule
differentiation, degenerate parameters, uniform versus generic Kalman rank,
low-frequency fallback, and exact uniform positivity certificates.

```text
main.py                 command-line interface and exact JSON/parameter input
gui.py                  desktop matrix editor
run_gui.bat             Windows launcher
tools/                  symbolic engine, derivations, reports, tree drawings and GUI helpers
examples/               supported JSON inputs
experiments/            research scripts, inputs, notes and generated reports
tests/                  mathematical, report and GUI regressions
docs/                   implementation review and supported model documentation
output/                 generated reports (ignored by Git)
NonSym.pdf              reference paper
```

See [the implementation review](docs/REVIEW.md) for mathematical boundaries and
[the research notes](experiments/RESEARCH_CANDIDATES.md) for exploratory systems and runs.
Generated reports and the reference paper are retained; obsolete implementations
and temporary extraction files have been removed.

## Paper

"Large-time asymptotics for hyperbolic systems with non-symmetric relaxation:
An algorithmic approach", Timothée Crin-Barat, Lorenzo Liverani, Ling-Yun Shou
and Enrique Zuazua, Journal de Mathématiques Pures et Appliquées 202 (2025),
103757. DOI: [10.1016/j.matpur.2025.103757](https://doi.org/10.1016/j.matpur.2025.103757).

```bibtex
@article{HypNonSym,
  title = {Large-time asymptotics for hyperbolic systems with non-symmetric relaxation: An algorithmic approach},
  journal = {Journal de Mathématiques Pures et Appliquées},
  volume = {202},
  pages = {103757},
  year = {2025},
  doi = {10.1016/j.matpur.2025.103757},
  author = {Timothée Crin-Barat and Lorenzo Liverani and Ling-Yun Shou and Enrique Zuazua}
}
```
