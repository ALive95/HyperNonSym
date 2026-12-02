# Bresse-Cattaneo example: system (2.2)

Preset **7** transcribes system (2.2) in *The asymptotic behavior of the
Bresse-Cattaneo system*, by Belkacem Said-Houari and Taklit Hamadouche.
All seven parameters `a,ell,k0,m,tau_q,beta,gamma` are positive; `ell` denotes
the paper's lower-case `l`.

## Equations and coordinates

In the paper's order `U=(v,u,z,y,phi,eta,theta,q)`, the equations are

```text
v_t     - u_x          + y + ell*eta                 = 0
u_t     - v_x          - ell*k0*phi                  = 0
z_t     - a*y_x                                     = 0
y_t     - a*z_x        - v + m*theta_x               = 0
phi_t   - k0*eta_x     + ell*k0*u                    = 0
eta_t   - k0*phi_x     - ell*v + gamma*eta            = 0
theta_t + q_x         + m*y_x                        = 0
tau_q*q_t             + beta*q + theta_x            = 0
```

The tool uses `V=T*U`, where `T=diag(1,1,1,1,1,1,1,sqrt(tau_q))`.
Thus its eighth coordinate is `sqrt(tau_q)*q`, and its Fourier amplitude is
the `z` in generated reports (distinct from the paper's third component `z`).
The heat coupling in symmetric `A` is `A[7,8]=A[8,7]=1/sqrt(tau_q)`
(one-based indices). The only nonzero entries of `Bs` are
`Bs[6,6]=gamma` and `Bs[8,8]=beta/tau_q`.

Consequently the Euclidean energy `|V|^2/2` is exactly the paper's energy
`(|v|^2+|u|^2+|z|^2+|y|^2+|phi|^2+|eta|^2+|theta|^2+tau_q*|q|^2)/2`,
and its derivative is `-gamma*|eta|^2-beta*|q|^2` in Fourier space.
The tests verify every equation and this weighted energy identity independently.

## Running the example

In the GUI, select **Bresse-Cattaneo (Said-Houari-Hamadouche, system 2.2)**
and click **Load example**. On the Parameters tab, leave values blank for a
symbolic calculation or fill them with exact numbers. Choose high, low or both
frequency regimes, then generate the report. Restart a GUI opened before this
preset was added to refresh its menu.

For a first experiment with all parameters set to one:

```powershell
python main.py --preset 7 --substitute a=1 ell=1 k0=1 m=1 tau_q=1 beta=1 gamma=1 --output output/bresse_cattaneo_unit
```

For a comparison satisfying the paper's stability relation
`alpha=(tau_q-1)*(1-a^2)-tau_q*m^2=0`, use:

```powershell
python main.py --preset 7 --substitute a=1/2 ell=1 k0=1 m=3/4 tau_q=4 beta=1 gamma=1 --output output/bresse_cattaneo_alpha_zero
```

Both commands keep the Kalman verification enabled and generate high- and
low-frequency reports. The first choice has `alpha=-1`; the second has
`alpha=0`. Fully symbolic calculations can take considerably longer. The GUI
allows cancellation and an optional Kalman hypothesis; the CLI equivalent is
`--skip-kalman`. Skipping verification does not skip the tree's rank decisions.

The generated exponents describe the construction implemented here. They need
not match the estimates proved using the paper's dedicated multipliers.
In particular, a fallback to the general Kalman construction is recorded in the
report and should not be interpreted as reproducing that paper's rate.

## First experiment results

Both numerical choices above were run in both frequency regimes:

| Parameters | Uniform Kalman condition | Construction | High exponent | Low exponent |
| --- | --- | --- | --- | --- |
| All parameters equal to 1 (`alpha=-1`) | Verified, rank 8 at order 5 | General Kalman fallback | 1 | 1 |
| `a=1/2,m=3/4,tau_q=4`, others 1 (`alpha=0`) | Verified, rank 8 at order 5 | General Kalman fallback | 1 | 1 |

For arbitrary positive symbolic parameters, the selected tree already reaches
rank 8 with nodes `Bs`, `Bs A`, `Bs Ba`, `Bs A^2`, `Bs A Ba`, `Bs A^3`.
Its first two expanded nodes are mixed branches. Their matrix-span assumptions
fail in the current implementation, so it does not use the dedicated tree
multipliers to distinguish the paper's two stability cases.

The four generated reports are in `output/bresse_cattaneo_unit_{high,low}.tex`
and `output/bresse_cattaneo_alpha_zero_{high,low}.tex`, with matching Markdown
and JSON files. They contain exact candidate energies and derivative identities.
The final absorption condition `R <= eta*G` for some `0 <= eta < 1` remains
conditional in these reports: no positivity certificate was obtained by these
runs. The displayed exponent is computed from the weighted Kalman Gram matrix;
it is not by itself a proved decay estimate for the candidate energy.

## Exact simplifications of the all-ones example

The reductions below apply to the reports with all seven physical parameters
equal to one. They were verified by exact matrix algebra. Write the Fourier
state as `U=(v,u,z,y,phi,eta,theta,q)` in this section; the third component `z`
is a scalar. Set `C=i*xi*A+Ba` and let `R` select components `eta,q`.
Then `Bs=R^*R`, `RR^*=I_2`, and `C^*=-C`.

### Keep recovered terms as squares

Set `Y_k=R*C^k*U`. These are two-component vectors, so the six zero rows in
each displayed `Bs*C^k` matrix can be omitted without changing any functional.
For example,

```text
Y_0 = (eta, q)
Y_1 = (-v-i*xi*phi, i*xi*theta)
Y_2 = (-y-(1+xi^2)*eta, -xi^2*(y+q)).
```

Writing `w_k=epsilon^(p_k)/xi^(2k)`, the entire current candidate is exactly

```text
L = |U|^2/2 + sum(k=1..5) w_k Re<Y_(k-1),Y_k>.
```

In particular, the recovered quadratic form in the first multiplier is

```text
w_1*|v+i*xi*phi|^2 + epsilon*|theta|^2.
```

Expanding that first square creates a mixed term with a minus sign and hides
its nonnegativity. With `Phi_1=w_1 Re<Y_0,Y_1>`, its exact balance is

```text
d_t Phi_1 + w_1*|v+i*xi*phi|^2 + epsilon*|theta|^2
 = w_1*((1+xi^2)*|eta|^2 + xi^2*|q|^2
        + Re(conj(eta)*y) + xi^2*Re(conj(q)*y)) - Phi_1.
```

For every multiplier define the small matrices `M_k=R*C^k*R^*`. The common
exact balance, before expanding products, is

```text
d_t Phi_k + w_k*|Y_k|^2
 = -w_k Re(<Y_(k-1),Y_(k+1)>
           + <M_(k-1)*Y_0,Y_k> + <Y_(k-1),M_k*Y_0>).
```

All odd `M_k` vanish because `C` exchanges the coordinate groups
`(v,z,phi,theta)` and `(u,y,eta,q)`. The first even matrices are
`M_0=I_2` and `M_2=-diag(1+xi^2,xi^2)`. These identities reduce repeated
calculations and provide a compact representation of the same energy.

### A short Kalman certificate

The ranks of the successive stacks through order 5 are `2,4,5,6,7,8`.
Choose, in this order, both rows from `R`, both rows from `RC`, and the first
row from each of `RC^2,RC^3,RC^4,RC^5`. The resulting 8-by-8 determinant is
exactly `-xi^4*(1+xi^2)`. This proves full rank at every real nonzero frequency
without evaluating the large Gram determinant. It does not replace the
frequency-weighted analysis needed to determine the dissipation exponent.

### What the high-frequency exponent means

For the unweighted-in-epsilon Gram matrix used to determine the exponent,

```text
G(xi) = sum(k=0..5) xi^(-2k)*(RC^k)^*(RC^k),
```

put `d=1/xi`, so each normalized row block is `R*(i*A+d*Ba)^k`.
At `d=0`, the Gram matrix has rank 6 and kernel spanned by `v,u`.
Order the state as the weak pair `(v,u)` followed by the other six components.
The leading 6-by-6 block is positive definite. Its leading principal minors
are `10,100,300,900,990,1089`.

After eliminating that block, the Schur complement on `(v,u)` is

```text
S(d) = d^2*I_2/11 + O(d^3).
```

This follows by computing the exact Taylor coefficients `G_0,G_1,G_2` and
forming `G_2[weak,weak]-G_1[weak,fast]*G_0[fast,fast]^(-1)*G_1[fast,weak]`.
Thus the two weak Gram eigenvalues have leading size `1/(11*xi^2)`; the
other six stay bounded away from zero. This explains the computed high
exponent 1. The coefficient `1/11` belongs to this Gram matrix, not to the
actual energy derivative or a proved decay inequality with that constant.

The main missing simplifications are therefore preserving squared norms,
discarding zero rows, using small matrix recurrences, exposing the weak
subspace, and seeking a simple nonzero minor before a full Gram determinant.
Deleting redundant observation rows from the multiplier construction itself
would change the energy and would require a new absorption argument.

## Test of zero mechanical damping

The program was also run with `gamma=0,k0=1` and all other parameters equal
to one, as motivated by Remark 2.2 of the supplied paper. The Kalman condition
fails: the final rank is 6 instead of 8, and no decay functional is asserted.
This is an exact undamped-subspace obstruction rather than a symbolic timeout.

Direct substitution into the paper's original equations confirms the family
`psi=theta=q=0`, `w=varphi_x/ell`, where
`varphi_tt-k0^2*varphi_xx+k0^2*ell^2*varphi=0`.
For the signs printed in the supplied paper this leaves nonzero conserved
energy, including at `k0=1`. See the
[full diagnostic](../output/bresse_cattaneo_gamma_zero_diagnostic.md)
for the command, invariant subspace, exact eigenvector and compatibility check.

A subsequent literature search identified the exact thermal non-decay result
in Djouamai and Said-Houari, *A new stability number of the Bresse-Cattaneo
system*, Math. Methods Appl. Sci. **41** (2018), 2827-2847,
[DOI: 10.1002/mma.4784](https://doi.org/10.1002/mma.4784).
Remark 4.3 of the available author manuscript gives the same undamped quadratic
factor. Our zero-gamma computation reproduces this known result and is not a
new literature result. Full references are included in the diagnostic.
