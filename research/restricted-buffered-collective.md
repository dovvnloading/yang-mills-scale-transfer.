# Restricted nonlinear buffered split via the far posterior score

**Research draft; admission record:** [restricted-buffered-collective](admissions/restricted-buffered-collective.json). This is not a proof of the unrestricted Yang–Mills scale transfer, a continuum limit, or mass gap.

## Contribution test and prior art

The abstract split and the strong-coupling estimates of [Bhattacharjee et al., v7, Theorem 114 and Remark 123](https://hexagonmath.org/pdf/2610.00341v7#page=68) are already established in that work. Their [Theorems 483 and 485 and Corollary 486](https://hexagonmath.org/pdf/2610.00341v7#page=263) establish layer support separation, covariance localization and cross-ratios for calm charts. More directly, [Lemma 489](https://hexagonmath.org/pdf/2610.00341v7#page=270) already bounds mixed directional derivatives of the log kernel for two distinct islands, holding the other island variables fixed. The derivative-decay method itself is therefore not a contribution here. Neither differentiation of normalized integrals nor the use of total variation to bound maximal correlation is new mathematics (see also [Polyanskiy and Wu, Theorem 1 and (9)](https://arxiv.org/pdf/1508.06025#page=5)). We do not formalize or count those as new theorems.

The precise proposed integration is the **direct collective, all-L² exterior-response estimate in the nonlinear canonical restricted fibre**, with a surface-order overlap and no ambient-volume factor, for the buffered observation fields of this repository. The existing Gaussian calculation in buffered-transfer §5 supplies this mechanism only for the additive law; nonlinear-fibre §3 gives restricted fibre coercivity, and §4 gives covariance localization of gradient-regular tests, not the coarse posterior or collective response. Adaptive-defect §6 treats fine-core TV at fixed V, not coarse-to-far response. Remark 123 of the cited preprint leaves the general weak-coupling split unproved, and [§X R, p. 93](https://hexagonmath.org/pdf/2610.00341v7#page=93) distinguishes coarse score covariance and its unresolved uniform estimates. The chart and observation fields in Lemma 489 are not established to coincide with the common Cartesian coordinates and augmented exterior below. Section 2 adapts the known mechanism to this interface; the substantive target is the sum in §4, with one surface-overlap factor. This is an application to a particular restricted joint law, not a priority claim about calm-field estimates or derivative methods. If the same all-L² collective result for these fields is found elsewhere, it should be cited instead of re-derived.

## 1. State the restricted joint law exactly

Use the straight path map of length two and the anchored tree variables T, coarse products V, and canonical free links U'_e as in buffered-transfer §6. Write the deviations of the free links in Cartesian coordinates
```
U'_e = q(u_e) R_e(V),  q(u)=(sqrt(1−|u|²),u).
```
Tree links are identity, pivot links are V, and R(V) is the known reference lift. Choose a coarse reference V⁰ with every coarse plaquette chordal distance from identity at most δ/4, δ=1/2048. This need not be a pure gauge; the reference can have nontrivial holonomy. Restrict V_i=q(v_i)V_i⁰ to a product box of half side
```
a_c=min(δ/64, 1/(4 sqrt(β))),
```
and u_e to a product box K of half side
```
a=min(δ/32, 1/sqrt(β)),     β≥240.
```
For points of the coarse box, |V_i−V_i⁰|≤sqrt(6)a_c<2.5a_c; a plaquette differs by at most 10a_c≤δ/4. Thus all V in this convex chart have coarse plaquette curvature at most δ/2. For every V the fine reference plaquettes have that bound. The Cartesian free boxes then meet the hypotheses of nonlinear-fibre §2, uniformly, including under conditioning on any fixed subset of free coordinates. In particular the exact conditional Wilson density in u has Hessian of its negative log density between β/80 and 33β. Its heat-bath inequality is C_F≤42240, and its gradient Poincaré constant is 80/β. The latter follows by the same weighted Neumann Bochner identity of nonlinear-fibre §3: solve −Lh=f−Ef, use m||∇h||²≤||Lh||² and integration by parts.

Let the coarse prior π be **any** probability supported on this product chart, and given V draw u according to the restricted fresh Wilson fibre
```
ν_V(du)=Z_V⁻¹ exp(−H_V(u)) du,  u∈K,
H_V(u)=β S(U'(u,V)) + (1/2) Σ_e log(1−|u_e|²).
```
Finally draw independent product Haar T and undo the tree gauge. The actual Wilson law restricted to these joint coarse/free charts is a particular such law (with its induced coarse prior). We do not assert that an arbitrary π is the unrestricted Wilson coarse marginal. This restriction need not be invariant under coarse-anchor gauges; it retains invariance under the nonanchor gauges used for T, and the canonical observation identities and the orthogonal projection inequality hold for this reconstructed probability law and nonanchor-invariant tests. It is not a claim about the unrestricted gauge-invariant law.

Use n≥2, integer buffer r≥4, n'=2n+2r, with n'+2≤N and 2n≤N−2, and the translated augmented fields of buffered-transfer §1/§6. For each cube x, condition on the coarse exterior G=G_x and split chart variables into near z and far Y according to the free-link tails inside/outside the expanded cube. All inner coarse cells are contained in the expanded cube. Every far free link's reference R is fixed by G; hence observing Y is equivalent to observing the raw canonical far links given G. T is independent and drops out of the augmented conditional predictions. All estimates below are uniform in G for which its conditional coarse law is defined.

## 2. Score differences are supported in the far collar

For two inner coarse assignments v⁰,v¹ in the conditional coarse box, interpolate their Cartesian v coordinates along a straight path; the fixed outer V held by G does not change. The path stays inside the full product box; the coarse prior need not have a density or be supported along the connecting path (the conditional Wilson kernel is defined on that whole box). Along the path the speed of every varied reference link is at most
```
s=4a_c ≤ min(1, 1/sqrt(β)).
```
Indeed the coarse parameter displacement has length at most 2sqrt(3)a_c and multiplication by the coordinate square-root Jacobian increases speed by at most sqrt(4/3). Each varied reference link lies in an inner two-cell. Denote `h=∂_t H`; the Haar Jacobian in the free chart does not depend on v. The free-coordinate gradient of h is supported on tails sharing a plaquette with a varied reference link (including the varied free link). This support has at most
```
M_s = 4(2n+2)^4
```
links: the inner cell footprint enlarged by one tail spacing, with at most four free links per tail. For a unit free-link chart direction the first derivative of q has norm <2, and if R is varied at the same link, the mixed derivative has norm at most 2s. In a plaquette containing a given free link, differentiating ∂_t with respect to that link hits at most four reference factors, each costing at most 2s; there are six plaquettes. The inverse operations are quaternion conjugations, which are linear isometries. Therefore, as a vector of link gradients,
```
||∇_z h|| ≤ 48 β s sqrt(M_s).
```
This bound holds pointwise, not only in expectation.

Let p_v(Y) be the far marginal density relative to Cartesian Lebesgue measure on its fixed chart box, after integrating the near coordinates z. For a unit vector b of far coordinate directions put H_b=∂_b H. Differentiating the normalization explicitly (a use of the known score covariance identity) gives, at every interior Y,
```
∂_b log p_v(Y) = −E_v[H_b |Y],
∂_t ∂_b log p_v(Y) = −E_v[∂_t H_b |Y] + Cov_v(H_b,h |Y).
```
The direct mixed derivative is zero: with buffer r≥4 no plaquette contains a varied reference link and a far link. Fixing Y leaves a rectangular near slice with the same uniform Hessian bounds. The near-coordinate gradient of H_b is supported on near free links sharing a plaquette with a far link. Its norm is ≤24β||b||. To verify the operator bound, each cross-link mixed derivative on one plaquette has norm at most (4/3)β, since the two free-link chart derivatives each have norm ≤sqrt(4/3). There are at most 18 partner occurrences in any link row or column; the resulting nonnegative block-norm matrix has row and column sums ≤24β. This controls its ℓ² operator norm, even when b is spread over the whole far collar. There is no Haar contribution to the mixed near/far derivative.

Distances are measured in the free-link shared-plaquette graph. A changed reference tail has at least r−1 sites of margin to the expanded cube endpoints; neighboring tails differ by at most one, and the support of each near gradient above is at most one adjacency layer from its source. Thus the two near-gradient supports are separated horizontally on the torus by at least ℓ=max(0,r−3) graph steps (a conservative bound which only needs the cell-containment and local-plaquette lemmas). The periodic distance has the same bound across seams. Apply the existing nonlinear-fibre §4 covariance bound on the near slice to these smooth tests, with Y held fixed. It gives
```
|∂_t ∂_b log p_v(Y)|
 ≤ (160/β) exp(−ℓ/400) (24β||b||)(48β s sqrt(M_s)).
```
This is uniform in Y and in the direction b. Integrating t∈[0,1] and taking the supremum over unit b yields the adapted operator input
```
||∇_Y log(p_v/p_v')(Y)|| ≤ D,
D = 184320 β s sqrt(M_s) exp(−ℓ/400).                 (A)
```
Moreover if a far link does not share any plaquette with a near free link, the corresponding H_b is independent of z and h, and its direct mixed derivative is zero. The corresponding component of (A)'s gradient vanishes **exactly**. All varying log-score rows lie in the one-site exterior tail collar, which has at most
```
B_c = (n'+2)^4 − n'^4
```
tails. Every translated collar containing a specified link tail is counted at most B_c times. No sum over the full fine exterior is used. The factor D uses a near-gradient operator covariance estimate, not a summation of pointwise cross-correlations over N⁴ far variables.

## 3. Close the buffered exterior-information estimate for arbitrary L² g

The far product chart is convex. Since log(p_v/p_v') has gradients supported in the collar, integrate along the straight segment between any two far observations. The diameter of its collar coordinates is at most 2a sqrt(12 B_c) (four links per tail, three coordinates each). Consequently
```
osc_Y log(p_v/p_v') ≤ Δ,
Δ = 2a sqrt(12 B_c) D.
```
Both marginal densities integrate to one and are strictly positive in the finite box; therefore their ratio cannot be strictly greater than or strictly less than one everywhere unless the ratio is identically one. It follows that
```
e^(−Δ) ≤ p_v(Y)/p_v'(Y) ≤ e^Δ.
```
This is a local relative likelihood-ratio bound, not just total variation. Since `p_G(Y)=∫p_v(Y) π(dv|G)`, the same interval bounds `p_v/p_G` for any coarse prior. For a coarse test g_x centered given G, its posterior mean is
```
u_x(Y,G) = ∫ g_x(v) (p_v(Y)/p_G(Y)−1) π(dv|G).
```
Cauchy–Schwarz gives the pointwise bound `|u_x(Y,G)|≤(e^Δ−1)||g_x||_(L²(π|G))`. Averaging and also using contractivity of conditional expectation gives
```
Σ_x ||u_x||² ≤ ε S0,
ε = min(1,(e^Δ−1)^2),  S0=Σ_x||g_x||².
```
This closes the restricted analogue of X_buf for all L² coarse tests, not only smooth ones. There is no assumption of a prior spectral gap or coarse covariance in this step.

## 4. Direct collective bound for the discarded responses

For the same arbitrary L² g_x, differentiate its posterior with respect to Y:
```
∇_Y u_x = Cov(g_x, ∇_Y log p_v(Y) |Y,G).
```
The finite-dimensional chart densities are positive and smooth over compact sets, so at fixed lattice size the differentiations against an L² coarse function are justified by bounded coefficients and Cauchy–Schwarz (the conditional coarse prior may be singular). Subtract the score at any reference inner assignment with the prescribed outer values; normalization makes that v-independent score drop out of the covariance. Inequality (A) bounds the norm of the remaining score difference by D uniformly in v and Y. Thus
```
||∇_Y u_x||² ≤ D² Var(g_x|Y,G),
E||∇_Y u_x||² ≤ D²||g_x||².
```
In particular ∇u_x has exact exterior collar support. This step remains valid if a coarse test concentrates on a very small set, because the estimate is a conditional covariance inequality, not a discarded-probability argument.

With w_x=(I−Q)u_x as in buffered-transfer §1, conditional on fixed V, w_x is centered in the *same restricted nonlinear fibre* and its gradient equals that of u_x. The gradient Poincaré bound 80/β holds in every such fibre. Apply it to W=Σ_x w_x and use Cauchy–Schwarz in each chart coordinate, counting only the B_c translated collars containing the corresponding tail:
```
||Σ_x w_x||² ≤ (80/β) E||Σ_x ∇w_x||²
              ≤ (80/β) B_c Σ_x E||∇u_x||²
              ≤ B_score S0,
B_score=(80/β) B_c D².
```
This is the targeted direct collective estimate with no separate normalized (D_buf) condition. It avoids a sum of individual far-region bounds proportional to total volume. All coordinates compared in the sum are the common free-deviation chart given V, not charts selected differently by x.

## 5. The resulting restricted one-step split and its exact limitation

Use the already derived augmented projection inequality of buffered-transfer §1 with (X_buf), (F), and the collective bound just established. For any 0<α<1, the existing Young step gives
```
E'_(n')(f) ≥ (1−α) Φ(f)
 + [1−ε−C_F B_score/(α n'^4)] (2n/n')^4 E^c_n(Q f).
```
Here C_F≤42240 from nonlinear-fibre §3 and Φ is the starred cube test on the reconstructed restricted joint law. Since a≤β^(-1/2) and s≤β^(-1/2), the explicit constants satisfy
```
Δ ≤ 368640 sqrt(12 B_c M_s) exp(−ℓ/400),
B_score ≤ 80 (184320)^2 B_c M_s exp(−2ℓ/400).
```
The right sides are independent of β and N. For doubling n and r=ceil(sqrt(n)) (starting sufficiently large), every factor of n is polynomial while the exponential dominates it; ε, B_score/n'^4 and the geometric loss r/n are summable. This closes the sufficient buffered split mechanism **for the stated restricted nonlinear law**, in the same precise sense as the earlier Gaussian control. It does not show that a single such box has significant probability, that the actual blocked law is a Wilson law, that the strong-curvature configurations can be paid for by the full cube energy, or that a sequence of restricted laws maps naturally into each other. The global-box obstruction in local-defect §1 makes those unproved issues unavoidable. In particular we have *not* proved H2 along the physical tuning.

**Next real obligation:** find an unrestricted localization/integration principle which transfers this collective posterior-score estimate out of the restricted charts with a controlled, summable error, or prove a counterexample to that principle. It must handle arbitrary L² test concentration and the changed effective action under iteration. Do not devote new work to the known TV bridge, generic log-concavity, or another constant refinement of the present restricted estimate unless it closes that named obstacle.

## Adverse review controls: what a weaker result cannot establish

These elementary examples are not new research results or Wilson configurations. They identify three failure modes for the proposed integration.

* A scalar likelihood-ratio oscillation bound does not imply a score bound. For integers m≥1, take normalized positive densities p±(y)=1±δ sin(2πmy) on [0,1], with 0<δ<1. The oscillation of log(p+/p−) is 2 log((1+δ)/(1−δ)) for every m, whereas its derivative at zero is 4πmδ. Thus the mixed derivative input in §2 cannot be replaced simply by differentiating Corollary 486's cross-ratio inequality. Lemma 489 supplies a genuine derivative bound on its own chart.
* A bound on each response gradient does not suffice without overlap control. If M identical nonzero centered residuals are summed, the ratio of the squared sum norm to the sum of squared norms is M. The B_c collar count in §4 is essential rather than an application of individual L² bounds alone.
* Even perfect within-chart contraction cannot prove the unrestricted exterior estimate. Let L and X be independent fair signs, coarse variable V=(L,X), far observation Y=L and G trivial. Given each chart label L, Y is constant and all chart-centered tests have zero prediction. But the unconditional centered test g=L satisfies E[g|Y]=g. A chart-to-full-law extension must separately control the label component E[g|G,L], not only g−E[g|G,L] or rare chart defects. For the intended model the corresponding chart labels and their energy must be derived, not assumed.

## Verification boundary

No new generic Lean theorem is added: the known analytic machinery is cited, and the finite geometric premises reuse the checked path/collar modules already in main. The independent checker exercises the new exact source-support separation and score derivative mechanism in all fine-origin phases, including periodic cases, and a separate nonlinear finite conditional quadrature of the mixed normalization derivative. These fixtures check the mechanism and an adverse design boundary, not the analytic all-L² inequality or a Wilson Monte Carlo ensemble. The full handwritten derivation, its relationship to the closest source theorems, and the unrestricted extension remain subject to review.

The diagnostic checked 32 translated origin phases across two torus/width configurations and 1,637,488 exact collar score rows. In the separate finite conditional quadrature the nonzero mixed score covariance and finite difference agreed to relative error 1.11×10⁻¹⁰; a rare-prior posterior derivative also agreed (absolute discrepancy about 1.1×10⁻⁷). The deliberately excluded direct reference/far coupling is checked by exact plaquette incidence. These numbers validate identities in a finite fixture, not the general bound or a physical gap.
