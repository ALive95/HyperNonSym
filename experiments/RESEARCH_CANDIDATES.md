**Research candidates for the Lyapunov program — 29 October 2026**

The most useful immediate targets are the laminated Timoshenko–Cattaneo system and a small passive coupling of Timoshenko to a damped oscillator. Two coupled beams provide a stronger explicitly stated open problem, but require a compatible-state reduction first. A nonplanar Bresse–Cattaneo system is a larger, longer-term possibility.

This is a targeted literature search, including follow-up searches through October 2026, not a certification of novelty. “Open in the cited paper” does not establish that the question remains open today. Where no resolution was located, that is the scope of the claim.

**1. Laminated Timoshenko–Cattaneo: an immediate audit and sharp-rate target**

A. Guesmia, *New decay rates for a Cauchy thermoelastic laminated Timoshenko problem with interfacial slip under Fourier or Cattaneo laws*, Mathematical Methods in the Applied Sciences 45 (2022), 3439–3462, [DOI 10.1002/mma.7989](https://onlinelibrary.wiley.com/doi/abs/10.1002/mma.7989). The accessible [2021 preprint](https://arxiv.org/pdf/2102.04336), Section 5(1), explicitly leaves optimality of the decay rates open. Its Cattaneo equation (2.3) fits our constant-matrix framework directly. I did not locate a subsequent resolution for precisely this whole-line model.

The input is `experiments/inputs/laminated_cattaneo.json`. It uses

\[
 Z=(c_1v,u,c_2z,y,c_3\phi,\theta,\eta,q),\qquad
 c_j=\sqrt{k_j},\quad g=\gamma,\quad h=k_4,\quad d=k_5.
\]

The variables `t1,t2,t3` are the paper's thermal selectors; its cases are the three coordinate vectors. The normalization has been checked symbolically against a separate transcription of the printed equations: with \(S=\operatorname{diag}(c_1,1,c_2,1,c_3,1,1,1)\), the JSON matrices equal \(SA_{\rm raw}S^{-1}\) and \(SB_{\rm raw}S^{-1}\). In particular, \(A=A^T\) and \(B_s=\operatorname{diag}(0,\ldots,0,d)\).

Our exact checks gave:

| Thermal selector | Parameters | Kalman result | Gram determinant |
|---|---|---|---|
| `(0,1,0)` | All positive parameters = 1 | Rank 8, verified for all real nonzero frequencies | \(\xi^{44}\) |
| `(1,0,0)` | All positive parameters = 1 | Rank 6; undamped factor \(\lambda^2+\xi^2\) | 0 |
| `(1,0,0)` | \((c_1,c_2,c_3)=(1,2,3)\), others = 1 | Rank 8, verified | \(22500\xi^{48}\) |

For the first row, our characteristic polynomial of \(L=i\xi A+B\) is

\[
\begin{aligned}
p(\lambda,\xi)={}&\lambda^8-\lambda^7+(5\xi^2+2)\lambda^6
 -(4\xi^2+2)\lambda^5+(8\xi^4+5\xi^2)\lambda^4\\
&-(5\xi^4+3\xi^2)\lambda^3+(5\xi^6+2\xi^4)\lambda^2
 -2\xi^6\lambda+\xi^8.
\end{aligned}
\]

Exact expansion gives two branches, as \(\xi\to+\infty\),

\[
\lambda_\pm=i\xi\pm\frac{i}{2}+\frac{i}{8\xi}
 +\frac{1\mp i}{4\xi^2}+O(\xi^{-3}),
\qquad \operatorname{Re}\lambda_\pm\sim\frac1{4\xi^2}.
\]

These are eigenvalues of **L**, so the time factors are \(e^{-\lambda t}\). The computation verifies the coefficient equations exactly and checks that the leading roots are simple after rescaling; the implicit-function theorem therefore justifies actual local eigenvalue branches, rather than only a numerical fit. Independent 65-digit spectral samples agree.

This conflicts with the uniform high-frequency damping asserted for equal mechanical speeds in the accessible preprint's Lemma 4.4 and Section 5(2). It is a discrepancy for that text which merits investigation; the final published version has not been checked. Before any public claim, compare that version, any corrections, and all hypotheses. The full eight-variable construction initially stalled on symbolic cofactor and small-parameter factorization calculations. After exact-arithmetic performance improvements, the program completed high- and low-frequency reports for both equal speeds and `(c1,c2,c3)=(1,2,3)`, with other positive parameters equal to one and selector `(0,1,0)`. Both returned construction exponents `alpha=2`, `beta=7`; positivity certificates were not requested.

**2. A proposed Timoshenko–oscillator coupling: small enough to explore now**

For positive \(a,g,\omega,d\), consider on the whole line

\[
\begin{aligned}
v_t-u_x+y&=0, & u_t-v_x&=0,\\
z_t-a y_x&=0, & y_t-a z_x-v+g p&=0,\\
p_t-g y+d p+\omega r&=0, & r_t-\omega p&=0.
\end{aligned}
\]

This is a proposed passive mathematical coupling, not a claimed constitutive derivation of a particular beam material. Its input is `experiments/inputs/timoshenko_resonator.json`, ordered as \((v,u,z,y,p,r)\). The oscillator has no spatial derivatives. The signs of \(g p\) and \(-g y\) make their energy exchange cancel, and

\[
E=\frac12\int_{\mathbb R}(|v|^2+|u|^2+|z|^2+|y|^2+|p|^2+|r|^2)\,dx,
\qquad E'=-d\|p\|_2^2.
\]

Let \(C=i\xi A+B_a\) and \(e_p\) select the fifth component. Our exact determinant calculation gives

\[
\det\begin{pmatrix}e_p^T\\e_p^TC\\\vdots\\e_p^TC^5\end{pmatrix}
=a^3g^4\omega\xi^8.
\]

Thus there are no undamped Fourier modes at nonzero frequency for these positive parameters. This does not give a uniform decay rate.

With \(g=\omega=d=1\), exact expansions of selected slow eigenvalue branches give:

| Tested speed | High frequency, \(\operatorname{Re}\lambda\) | Low frequency, \(\operatorname{Re}\lambda\) |
|---|---|---|
| \(a=1\) | \(\frac1{4\xi^2}+O(\xi^{-3})\) | \(\frac12\xi^6+O(\xi^7)\) |
| \(a=2\) | \(\frac1{18\xi^4}+O(\xi^{-5})\) | \(2\xi^6+O(\xi^7)\) |

For example the high-frequency branches are

\[
\begin{aligned}
a=1:\quad& i\xi+\frac i2+\frac{3i}{8\xi}
 +\frac{1/4+i/16}{\xi^2}+O(\xi^{-3}),\\
a=2:\quad& i\xi-\frac{i}{6\xi}+\frac{25i}{216\xi^3}
 +\frac1{18\xi^4}+O(\xi^{-5}).
\end{aligned}
\]

These are obstructions to faster uniform Fourier damping. They are **not yet matching upper bounds for the full semigroup**, nor a classification for all unequal speeds. They suggest testing high-frequency exponents \(\alpha=1\) versus \(2\), and low-frequency exponent \(\beta=3\), in the program's convention \(\xi^{-2\alpha}\), \(\xi^{2\beta}\).

The existing program completed five-multiplier Kalman constructions for both tested speeds, returning \(\alpha=2\) and \(\beta=5\). Those are construction outputs, not optimality or positivity certificates. The gap with the spectral branches makes this a useful test of sharper simplification, multiplier choice and frequency weights.

The broad beam–resonator idea is established: [Russillo, Failla and Fraternali (2021)](https://arxiv.org/abs/2104.04870) study Timoshenko sandwich beams with damped local resonators. [Xu, Rahmati and Badpar (2018)](https://www.wseas.org/multimedia/journals/mathematics/2018/a285906-038.php) study dynamic feedback with internal delays. Neither reference establishes novelty of our system. Eliminating our oscillator, with zero oscillator initial data, produces a feedback transfer function \(g^2s/(s^2+ds+\omega^2)\); an equivalence search in distributed dynamic feedback and oscillatory memory is needed before calling it new.

A stronger research question would classify a family

\[
U_t+A U_x+B_mU+G R=0,\qquad
R_t-G^TU+(J+D)R=0,
\]

with \(A=A^T\), \(B_m=-B_m^T\), \(J=-J^T\), \(D\ge0\). The standard energy identity is \(E'=-\int R^TDR\). Choose sparse oscillator chains and determine how attachment position, chain length and coincident wave speeds affect sharp dissipation. The passive block construction is standard; the prospective contribution is the exact decay classification and constructive multipliers.

**3. Coupled Timoshenko beams: an explicit optimality question**

A. Guesmia, *On the well-posedness and stability for carbon nanotubes as coupled two Timoshenko beams with frictional dampings*, JAAC 14 (2024), 2572–2621, [paper](https://www.jaac-online.com/data/article/jaac/preview/pdf/jaac-14-5-2572.pdf). Section 9(4) explicitly leaves optimality unresolved for cases (6.1) and (6.2). These are damping only one rotational equation, or damping both equations of just one beam. Theorem 6.1 gives solution-norm rates \(t^{-1/18}\) and \(t^{-1/14}\), respectively. I did not locate a follow-up resolving those exact cases.

This is a bounded-interval problem. Its displacement coupling makes a naive nine-component constant-matrix formulation contain an extra nonphysical mode. With normalized strains \(q_1=c_1(\varphi_x+\psi)\), \(q_2=c_2\psi_x\), \(q_3=c_3(w_x+z)\), \(q_4=c_4z_x\) and \(r=\sqrt{k_0}(w-\varphi)\), compatible Fourier states satisfy

\[
i\xi(q_3/c_3-q_1/c_1)-q_4/c_4+q_2/c_2+\xi^2r/\sqrt{k_0}=0.
\]

We must respect that constraint and the boundary conditions before interpreting a full-state Kalman failure or claiming an improved PDE rate. This reduction is not implemented in the current engine. A diagnostic input, `experiments/inputs/coupled_timoshenko_constrained.json`, now encodes this nine-state formulation. Here `k=sqrt(k0)`, and the order is `(q1,u1,q2,u2,q3,u3,q4,u4,r)`. `experiments/run_coupled_beams_diagnostic.py` verifies symbolically that the constraint is conserved, then runs both damping configurations with `c1,c2,c3,c4=1,2,3,4`, `k=1`. Both have full-space Kalman rank 8/9. No physical non-decay conclusion or decay functional is asserted from that full-space result.

Adding heat to two coupled beams is already an active literature: [Apalara and Almutairi, Lord–Shulman thermoelasticity](https://www.aimsciences.org/article/doi/10.3934/dcdss.2025020), and a [2026 extension including memory](https://www.aimsciences.org/article/doi/10.3934/dcdss.2026176?viewType=HTML). Merely adding thermal equations would therefore be a weak novelty claim.

**4. Nonplanar Bresse with Cattaneo heat: a larger inferred direction**

P. R. de Lima, *Analysis of an abstract thermoelastic system and applications to nonplanar Bresse models*, JMAA 554 (2026), 130007, [DOI 10.1016/j.jmaa.2025.130007](https://www.sciencedirect.com/science/article/abs/pii/S0022247X25007887), develops a framework for Fourier thermoelasticity and nonplanar Bresse applications. Replacing its thermal law by Cattaneo and studying whole-line sharp decay is a possible extension inferred here, not a stated open problem of that paper. Existing generalized Bresse–Cattaneo results must be compared first, including [de Lima (2025)](https://doi.org/10.1080/00036811.2024.2369200).

A version with five mechanical fields, three temperatures and three fluxes would have about sixteen first-order states. It is much less suitable for our present symbolic implementation than the six- and eight-state examples above. No matrices or claims of novelty have been established for this direction.

**Files and reproducibility**

The JSON examples load through the program's existing input mechanism. The standalone research scripts use the same `System`, Kalman and construction routines as the application. They do not change the production engine or overwrite the open Bresse report. From the repository root:

```powershell
python experiments/screen_research_candidates.py resonator_equal --construct
python experiments/screen_research_candidates.py resonator_unequal --construct
python experiments/screen_research_candidates.py laminated_equal
python experiments/screen_research_candidates.py laminated_first_equal
python experiments/screen_research_candidates.py laminated_first_unequal
python experiments/research_spectral_checks.py
python experiments/run_coupled_beams_diagnostic.py
```

Results are saved under `experiments/output/`, which Git ignores. The local `experiments/output/RUN_SUMMARY.md` indexes the complete derivation reports. The spectral script uses SymPy and its mpmath dependency. It verifies the normalization, exact observability determinant, series coefficients and simple-root conditions, then records explicitly labelled numerical samples. The eight-state example can now complete its full construction: rational-field Gram inversion replaces separate expanded cofactors, and dyadic epsilon weights are simplified by cancellation and common-factor extraction. All 51 regression tests pass with these changes.

For an immediate project, audit the laminated example against the final article and use the six-state oscillator family to improve the constructive bounds. For a paper framed around an explicitly published open question, the two-beam cases are the strongest lead once their compatible-state reduction is available.
