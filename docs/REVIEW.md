# NonSym implementation review

Reviewed all Python source files, README, the existing output, the three equation
images, project configuration, and the full 51-page NonSym paper including its
appendices. Git internals and compiled caches are not implementation sources.

## What prevented reliable automation

1. `main.py` invoked only a tree builder and two separate functional renderers.
   `tools/functional.py`, containing attempted multiplier differentiation, was
   not connected to that workflow.
2. `tree.py` collected a whole level against an unchanged stack. Later decisions
   on that level did not account for already selected children, contrary to the
   paper's sequential selection. Its fixed ten-iteration cap could also stop a
   legitimate construction.
3. `dx` in the functional builder was a scalar symbol multiplying `U`, rather
   than a derivative or a Fourier multiplier. `U.T*U` did not represent the
   Hermitian Fourier energy of complex amplitudes.
4. The old physical-space simplification replaced `u_i * dx(u_j)` by
   `dx(u_i) * u_j` without the minus sign from integration by parts. The mixed
   derivative also had a damping sign error. These are mathematical errors,
   not cosmetic simplification issues.
5. `compute_m_symbolic` divided two expressions evaluated at a symbolic `U`.
   The existing output explicitly contains an `m` depending on components of
   `U`. The paper requires a single real constant, depending at most on system
   parameters, that works for every solution. The new engine solves all entries
   of the integrated derivative-coefficient matrix identity simultaneously.
6. Mixed correction terms were duplicated inconsistently. The numeric symbolic
   builder used `2*m` inside each child, giving `4*m` in total, while the LaTeX
   builder used one `m` per child. The new report and complete functional use
   the same term objects and agree exactly.
7. Mixed assumptions, positive semidefiniteness, and the inhomogeneous Kalman
   condition were not verified. Full rank of a stack of separate matrix words
   does not imply the frequency-dependent condition (2.2).
8. The discrepancy was inferred only from whether a name ended in A or Ba.
   Mixed paths, cancellations, low frequencies and the epsilon-index shift
   require information from the construction itself.

## Representation used in the replacement

For real constant matrices, set `L=i*xi*A+B`, `z_t=-L*z`. A multiplier
`Re((P*z)* (Q*z))` is represented by the Hermitian matrix
`K=(P.H*Q+Q.H*P)/2`. Its derivative is

```text
-z.H * (L.H*K + K*L) * z.
```

This is the Fourier version of the physical-space product rule and integration
by parts. A one-derivative real bilinear form integrates to zero for every U
precisely when its coefficient matrix is symmetric. This yields an exact finite
linear system for `m`, rather than a state-dependent quotient. It also permits
an independent check of every differentiated multiplier against the assembled
matrix identity.

The base energy has dissipation `z.H*Bs*z`. It equals `|Bs*z|^2` only in special
normalizations, such as an orthogonal projection. We retain the actual Bs in
all computations.

The sequence `p_k=7/4-3/2^(k+1)`, `q_k=2^(-k)` satisfies the strict inequalities
of Definition 4.2 for k>=2. It need not reproduce the illustrative epsilon
powers printed in Section 9 to implement the construction.

## Checks against the paper

| Example | Constant m | High-frequency cancellation | Generic / cancelled exponent |
| --- | --- | --- | --- |
| Section 9.1 | 1/b^2 | a^2=b^2 | 1 / 0 |
| Section 9.2 | 1 | a^2=1 | 1 / 0 |
| Section 9.3 | 1 | c^2+d^2=1 | 1 / 0 |

The Section 9.1 low-frequency Kalman Gram matrix has exponent beta=2.
Sugimoto gives exponent 1 in both regimes. The implementation checks actual
matrix products and does not assume that products of A and Ba commute.

## Places where a literal transcription is unsafe

These observations describe the supplied PDF and explain implementation choices;
they do not affect the separately computed exact identities.

- Page 24, (5.8), expands the Ba functional with an extra spatial derivative,
  whereas its definition and the Fourier examples use the derivative-free
  Ba functional. The implementation follows the original definition and
  differentiates it directly.
- Page 27, the left-hand side of (5.12) names `X A^2` while the functional
  immediately above it is built with `X A Ba`. The general Kalman fallback is
  used instead of implementing mixed Case 2 from that display.
- The Section 8 argument uses a transpose shortcut for products of A and Ba.
  In general `(A*Ba).T=-Ba*A`, which need not equal `-A*Ba`. Consequently those
  shortcuts are not used; all products retain their order.
- Section 7's stated high-frequency norm exponent and the derivation/examples
  have an apparent factor-of-two inconsistency. Reports derive the norm decay
  directly from a bound with frequency factor `|xi|^(-2*alpha)`, giving
  `t^(-s/(2*alpha))` for H^s data, consistently with Section 3 and Section 9.

## Remaining boundaries

- Dedicated mixed high-frequency Case 2 tree construction is not implemented.
  Mixed low-frequency branches likewise use the paper's general construction.
- General symbolic parameter stratification is not automated. The report
  lists coefficient equations; supplying a relation reruns the entire analysis.
- The exact positivity search currently accepts rational numeric matrices and
  has finite search limits. It can report an inconclusive search. It neither
  samples frequencies nor equates a symbolic candidate with a proven function.
- A high-frequency certificate may start above 1. Its intermediate-frequency
  gap is stated explicitly; it is not silently covered by that certificate.
- No assertion of an optimal tree or optimal decay rate is made. Such a search
  is a separate research direction in the paper itself.

The obsolete modules were removed after the replacement engine was validated.
This review retains the reasons for the mathematical and implementation choices.
