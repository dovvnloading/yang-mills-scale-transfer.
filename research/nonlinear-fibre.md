# Nonlinear Wilson-fibre coercivity with an explicit bad-field defect

**Status.** Draft analytic derivation for fresh four-dimensional SU(2) Wilson measures, with independent finite geometry and exact quaternion derivative checks. This extends the buffered canonical-coordinate interface: the measure in the restricted fibre is the actual nonlinear Wilson density, not a Gaussian law or a Gaussian approximation. The analytic results are handwritten and have not received independent peer review. The unrestricted uniform fibre estimate, coarse response, blocked-law estimates and physical Hamiltonian mass gap remain open.

## 1. Differentiate the exact group identity

Use the geometry of [buffered-transfer.md](buffered-transfer.md). Fix the coarse products V and set all anchored tree links to identity and straight-path pivots to V. In this canonical gauge let U_e denote the remaining configuration (including its fixed links), R_e(V) the reference lift, and P_p the positively oriented elementary plaquette product. The action before multiplying by β is

```
S(U) = Σ_p (1−Re P_p) = 1/2 Σ_p |P_p−1|².
```

All norms of quaternions are Euclidean; multiplication by a unit quaternion is an isometry. Consider an arbitrary differentiable curve in the fixed fibre, so the tree and pivot links and R are constant. Write t_e=|U'_e| for its speed (zero on fixed links) and p_p=|P'_p|, where primes here mean time derivatives, not the canonical gauge transformation.

The two paths in each reordering have endpoint separation at most two in any coordinate. Their holonomies differ by exactly the product of the adjacent-swap differences:
```
U_e R_e⁻¹ = ∏_(j=1)^m C_j P_(p_j)^(±1) C_j⁻¹.
```
Here C_j is the prefix holonomy *before* the transposed pair in the j-th current word, the sign is the order of the two distinct directions, and m≤6. To verify the product, multiply consecutive holonomy quotients A_j A_(j+1)⁻¹; common suffixes cancel, leaving the conjugated plaquette. Both endpoints of the full telescoping product are the canonical edge and reference lift, since anchored tree paths are fixed. This identity holds at arbitrary field values, not just in the tangent approximation.

Suppose every plaquette has chordal deficit |P_p−1|≤δ. Inversion preserves speed and distance to identity. For a unit quaternion P and C,
```
|(C P C⁻¹)'| ≤ |P'| + 2 |C'| |P−1|.
```
Indeed differentiate C(P−1)C⁻¹; the two derivative terms containing C vanish at P=1. The speed of a prefix is bounded by the sum of the speeds of its constituent links. Differentiating the product, using the triangle inequality, and applying Cauchy–Schwarz first to the swap sum and then separately to each prefix sum, gives
```
||t||₂ ≤ sqrt(20) ||p||₂ + 2δ sqrt(85) ||t||₂.
```
The former squared coefficient is the known weighted plaquette overlap. The latter squared coefficient is the **prefix overlap**: each constituent positive link of prefix j receives weight m·length(prefix j), with multiplicity, and the maximum total after all translations is 85. The finite local table in NonlinearFibre.lean checks this value over every parity and direction; the N=4,6 periodic enumeration independently checks the same maximum. For arbitrary even N≥4, each local occurrence whose relative tail has the specified parity translates by a unique even anchor to a given edge with that parity. This is the same translation argument as for 20; it preserves multiplicity across seams.

Thus, with δ=1/2048, using sqrt(85)≤10 and 2δ·10≤1/64,
```
Σ_p |P'_p|² ≥ (63/64)²/20 Σ_e |U'_e|².             (A)
```
This is a nonabelian differential coercivity inequality at *any* small-curvature background, even when link values themselves are far from identity. It does not require a global trivial holonomy or a gauge with all coarse links small.

## 2. A volume-independent Hessian of the actual Wilson density

Use a linkwise positive quaternion chart for the free links:
```
U_e(u_e) = (sqrt(1−|u_e|²),u_e) R_e(V),     u_e ∈ R³.
```
Fixed links do not vary. On |u_e|≤1/2, along a straight chart variation u+sv (s near 0), differentiation of the square root gives
```
|v_e|² ≤ |U'_e|² ≤ (4/3)|v_e|²,
|U''_e| ≤ (1−|u_e|²)^(-3/2)|v_e|² ≤ 2|v_e|².
```
These bounds also hold for inverses of the links because quaternion conjugation is linear. In the plaquette product, the second derivative contains four single second derivatives and twice each unordered pair of first derivatives. Hence
```
|P''_p| ≤ 6 Σ_(e∈p)|v_e|²,
Σ_p |P''_p| ≤ 36 ||v||²,
Σ_p |P'_p|² ≤ 32 ||v||².
```
For the last two inequalities a positive link occurs in exactly six plaquettes; use four terms per plaquette and Cauchy–Schwarz for the first derivative and 2ab≤a²+b² for the second. Combining with (A),
```
S''(u)[v,v] = Σ_p (|P'_p|² + ⟨P_p−1,P''_p⟩)
 ≥ [(63/64)²/20 − 36/2048] ||v||² ≥ ||v||²/40,
S''(u)[v,v] ≤ (32+36/2048)||v||² ≤ 33||v||².       (B)
```
The lower rational inequality after multiplying by 81920 is 3969−1440≥2048. These are analytic inequalities at every point of the stated small-curvature region, not bounds derived from sampled eigenvalues.

The reference lift R(V) has plaquette product either identity (unless both active directions cross an even cell boundary) or exactly the orientation-matching coarse plaquette (both parities odd). This follows by canceling the repeated coarse link when only one direction crosses; if both do, the four link products are the four coarse links of the corresponding coarse square. It does not require commuting coarse links. The independent exact fixture checks this with arbitrary Q8 assignments, including wraparound.

Let V be in the sector where every coarse plaquette has chordal distance to 1 at most δ/2. Restrict the linkwise chart to the product box K=[−a,a]^(3d_f), with a=δ/32 and d_f the number of free links. Then |u_e|≤sqrt(3)a≤2a; |(sqrt(1−|u_e|²),u_e)−1|≤2|u_e|≤4a. A tighter bound |q−1|≤sqrt(2)|u_e|≤sqrt(6)a≤(5/2)a is convenient: it follows from |q−1|²=2(1−sqrt(1−|u|²))≤2|u|². Thus a plaquette differs from its reference by at most 4·(5/2)a=10a≤δ/2. Every point in K satisfies the hypotheses of (B) (including link norms ≤1/2). The axis-aligned box is a computational coordinate restriction, not a gauge-invariant definition of a phase; the inequalities below apply to all square-integrable functions regardless, including gauge-invariant ones. The sufficient curvature event in §5 is gauge invariant.

By Haar disintegration in buffered-transfer §6, the actual conditional Wilson law at fixed V has product Haar reference on the free links. In the chart, with restricting and normalizing on K, the negative log density relative to Lebesgue measure is, up to a constant,
```
H(u)= β S(U(u)) + (1/2) Σ_e log(1−|u_e|²).
```
The sign of the Haar term is important: it is concave, not convex. Its Hessian on |u|≤1/2 is bounded below by −3 I and above by 0 (use 1/(1−r²)+2r²/(1−r²)² ≤20/9). For β≥240, (B) implies
```
(β/80) I ≤ H''(u) ≤ 33β I     for every u∈K.        (C)
```
Write ν_V for this restricted but otherwise exactly interacting conditional law. The constants in (C) are independent of volume and of V in the specified coarse sector.

## 3. Direct heat-bath bound in the restricted interacting law

A gradient Poincaré inequality is not automatically a heat-bath inequality for all L² functions. We use the following elementary product-box argument, also related to the general variance tensorization for strongly log-concave Gibbs samplers of [Ascolani, Lavenant and Zanella, Corollary 3.7 (arXiv:2410.00858v2)](https://arxiv.org/html/2410.00858v2#S3.SS2). The separate argument here permits the hard product-box restriction explicitly.

For a positive smooth density e^(−H) on a finite Euclidean box, suppose m I≤H''≤L I with 0<m≤L. Partition its real coordinates into any nonempty disjoint blocks B. Let `L_H=Δ−∇H·∇`, and L_B its sum over block coordinates. All integrals are with respect to ν. For g=f−νf, solve −L_H h=g with Neumann boundary and νh=0. Existence follows by the weak variational equation: on the fixed finite box the smooth density is bounded above and away from zero, and the finite-dimensional Neumann Poincaré inequality (e.g. cosine expansion for Lebesgue measure) gives coercivity. This existence argument need not have dimension-independent constants. The weak solution belongs to H²: its unweighted Neumann equation has right side in L² because ∇H is bounded on this fixed box, and the product cosine expansion of the Neumann Laplacian gives H² regularity and approximations in H² by smooth cosine polynomials. The unweighted weak Neumann equation is obtained by using test functions divided by the smooth positive weight. Consequently the following integration-by-parts identities can first be computed for cosine polynomials and then passed to the H² limit. The flat faces have no second fundamental form; the normal derivative vanishes there, as do its tangential derivatives.

For each block, integration by parts with the other coordinates fixed gives E[L_B h | u_(B^c)]=0 and the weighted Bochner identity
```
∫ (L_B h)² = ∫ ||D²_BB h||_F² + ∫ ⟨∇_B h,H''_BB ∇_B h⟩.
```
For the full box there is the same identity with all coordinates. Summing the block identities, and comparing to the full identity using the upper and lower Hessian bounds,
```
Σ_B ||L_B h||² ≤ (L/m) ||L_H h||².
```
Now, by orthogonality to the complementary coordinates and Cauchy–Schwarz,
```
||g||² = Σ_B ⟨−L_B h, g−E[g|u_(B^c)]⟩
 ≤ sqrt((L/m)||g||²) sqrt(Σ_B E Var(g|u_(B^c))).
```
After division (or trivially if g=0), this gives
```
Var_ν(f) ≤ (L/m) Σ_B E_ν Var_ν(f|u_(B^c)).        (D)
```
It holds for all L² functions, not just smooth functions (the Poisson right side was an arbitrary centered L² test). The ratio L/m is not multiplied by the block dimension. Taking L=33β,m=β/80 gives 2640.

To get the actual translated cube form of the canonical test, take 1≤n'≤N. Divide each fine circle of length N into q=ceil(N/n') intervals of length at most n', and use the Cartesian products as blocks of free-link tails. Skip empty blocks. Each nonempty block lies within the side-n' cube with the same origin; heat-bath conditional variance is monotone with inclusion of the updated set. Apply (D) to the partition, and average over all N⁴ translations. Since every block origin becomes uniformly distributed and there are at most q⁴ blocks, the normalized translated cube form Φ_K is sufficient:
```
Var_(ν_V)(f) ≤ 2640 (n' q/N)^4 Φ_K(f)
             ≤ 42240 Φ_K(f).                      (E)
```
If n' divides N the sharper constant 2640 applies. This proves a volume-, coupling- and cube-size-uniform heat-bath inequality in the specified restricted **nonlinear** Wilson fibre, not just a derivative bound for smooth functions.

## 4. Nonlinear restricted covariance localization

For smooth f,g on the same box, let h solve −L_H h=g−νg. In addition to (C), H'' has block support on free links that share an elementary plaquette (and diagonal link blocks). The Haar correction is block diagonal. Every link has at most 18 distinct other links sharing its plaquettes. Let A,B denote supports of the link gradients of f,g, and ℓ their separation in this graph. On link e put a positive weight w_e=exp(γ min(dist(e,B),ℓ)); use w=exp(γℓ) on disconnected components and the same weight for its three real coordinates. Take γ=1/400.

Differentiate the Poisson equation. For its gradient v=∇h the formal equation is (−L_H+H'')v=∇g. Its weighted weak form with test W²v (W diagonal in components) is justified on the rectangular box: for each coordinate j, ∂_j h has zero trace on its own normal faces; testing the differentiated equation against H¹ functions zero on those faces gives the mixed boundary form with natural Neumann condition on the others. One can obtain it by differentiating the smooth cosine approximations and integrating by parts against these tests; the terms pass by H² convergence and weak differentiation of L_H h. In particular the diffusion term is Σ_j w_j² ∫|∇v_j|², nonnegative, as the weights are constants with respect to configuration coordinates.

For real v, the quadratic form of W H'' W⁻¹ equals that of H'' plus a symmetric off-diagonal perturbation multiplying each link block by cosh(log(w_e/w_b))−1. Neighboring weights differ in log by at most γ. Each off-diagonal 3×3 block of H'' has norm at most 33β, and cosh(γ)−1≤γ² for 0≤γ≤1. The row-sum bound on block operator norm (symmetric weights) gives perturbation norm at most 18·33β γ² ≤ β/160. By (C), the weighted gradient equation and Cauchy–Schwarz imply
```
(β/160) ||Wv||² ≤ ⟨Wv,W∇g⟩,
||Wv|| ≤ (160/β)||∇g||.
```
The last identity uses w=1 on the gradient support B. Since the weights on A equal exp(γℓ), and Cov(f,g)=∫⟨∇f,∇h⟩ by the Poisson equation,
```
|Cov_(ν_V)(f,g)| ≤ (160/β) exp(−ℓ/400)
                     ||∇f||_(L²(ν_V)) ||∇g||_(L²(ν_V)).     (F)
```
This is a nonlinear analogue of fibre covariance decay for **gradient-regular tests** in the restricted actual Wilson law. It is not the maximal L² conditional correlation with the coarse interior and does not establish the collective boundary score for arbitrary L² coarse observables. The needed coarse-conditional mixing and large-field control remain separate.

## 5. Exact defective bound for the full fresh-Wilson fibre

No small probability is used as an all-functions operator bound. At each fixed V let μ_V be the *unrestricted* canonical conditional law and let B_V be the chart box event above when V is in the good coarse sector; otherwise B_V is empty. Define p(V)=μ_V(B_V) and the exceptional event
```
D = {p(V)<1/2} ∪ {U∉B_V}.
```
For an arbitrary real f set k=f−E[f|V]. When p≥1/2, center k on B_V at its restricted mean m_B. Since ∫k dμ_V=0, p m_B=−∫_(B_V^c)k dμ_V. Cauchy–Schwarz gives
```
Var_(μ_V)(f)
 = p Var_(ν_V)(f) + p m_B² + ∫_(B_V^c) k² dμ_V
 ≤ p Var_(ν_V)(f) + (1/p) ∫_(B_V^c) k² dμ_V.
```
For each canonical cube update with far variables fixed, split the conditional law into B_V and its complement. The ordinary total variance inequality gives p Φ_K(f)≤Φ_full(f) after integration over the far variables. Thus (E) yields, on p≥1/2, the full cube energy with 42240 and a penalty 2∫_(B_V^c)k². On p<1/2 simply charge the entire fibre variance to D. Averaging over V proves the actual unrestricted fresh-Wilson **defective fibre inequality** in the starred fields of the buffered argument:
```
||f−Qf||² ≤ 42240 Φ_full(f) + 2 E[(f−Qf)² 1_D].            (G)
```
All constants are uniform for β≥240 and even N≥4. The defect is essential: it explicitly charges concentration of the test on poorly behaved configurations rather than treating their probability as an operator norm. This is not full (F) of the buffered proof, because the defect has not been absorbed.

For scale intuition only, the real-deficit exponential bound in [the growing dyadic variance draft](https://github.com/dovvnloading/yang-mills-scale-transfer./blob/47b65dbd3449f849f7fc4a72b75d325327ae3eb8/research/weak-variance-window.md) gives a probability estimate in its stated setting. If every fine plaquette has chordal distance ≤ε=a/6=δ/192, the four-detour coarse plaquette bound gives coarse curvature ≤4ε≤δ/2 and the six-swap link estimate gives |U_e R_e⁻¹−1|≤6ε≤a. Thus all free links are in the positive chart box. The full-law probability of failing the good event is at most 6N⁴ exp(K_N(β)−βε²/4) by union bound using that draft. Also P(D)≤2P(U∉B_V) because, on the coarse sectors p<1/2, p≤1−p. The resulting probability estimate is useful only when its right side is small; our explicit cutoff/rate is extremely conservative and is not shown adequate on physical scaling trajectories. More importantly, even a small bound would not imply E[k²1_D] is small for arbitrary L² tests. The exact next problem is to control that **weighted defect** by an appropriate full cube energy, not merely count exceptional plaquettes.

There is a decisive negative control on global Hessian convexity: with V identity, put one free link at −1 and all other links at identity. The six incident plaquette products are −1; varying that link along a unit geodesic gives S''=−6, exactly. One cannot extend the local Hessian bound to the full compact fibre just by continuation. This does not itself refute full heat-bath coercivity.

## 6. Local version for a fixed exterior

The whole-torus small-field event used to state (G) is deliberately conservative. There is a local Hessian version with no restriction on distant exterior fields. If variations are supported on an arbitrary subset A of free links, in the differentiated path argument sum the left-hand side only over variable links. A path starts at the even anchor of its varied link and every prefix and plaquette used in its reordering has link tails within sup-norm distance two of the original tail in a lifted coordinate chart. All plaquettes incident to a varied link have tails within one. Assume that every plaquette used by those paths and every incident plaquette has chordal distance at most δ on the varying configurations. Those are the only plaquettes needed in (A) and (B): other action factors are constant, and restricting the weighted incidence sums cannot increase their maxima. A sufficient condition on the entire chart box of A is that the relevant reference plaquettes are good and all their fixed exterior links are close to their reference lift; no assumptions are needed on links farther away. The same Hessian, block heat-bath and gradient-covariance estimates apply to the actual conditional density on this local box with arbitrary distant boundary data, provided those local premises hold. Thus a next step can work with local bad regions instead of attempting to make every plaquette in the entire lattice good at once. This local statement does not itself localize or absorb the full-variance defect in (G).

## Validation and scope

- Lean certifies the finite prefix overlap 85, replay, and the arithmetic constants (the analytic differential identities, chart/Boechner proof, conditional variances and probability argument are not Lean-formalized).
- Run `python -O research/check-nonlinear-fibre.py`: exact integer quaternion jets through order two test the telescope and the entire fixed-fibre identity at arbitrary noncommuting signed-coordinate assignments, independently computing the overlaps 20 and 85 at N=4,6. Separate numerical directional Hessian exercises use nontrivial seam holonomy, coarse Q8 gauges, small nonzero coarse plaquette curvature and free charts. The audit checked 6,208 exact second-order path identities. The two numerical Hessian Rayleigh quotients were 6.0078653 and 6.0152499; an independent central second difference of the scalar Wilson action matched each to relative error below 3.1×10⁻¹³. A deliberately corrupted prefix conjugation was rejected even under Python optimization. These are not Wilson-measure samples or certified spectral extrema. The large-curvature negative control is exact.
- The restricted heat-bath and localized covariance estimates and full defective inequality apply only to a fresh Wilson input. Iterated pushed-forward measures need their own effective action estimates. The coarse-start hypothesis, the all-L² weighted-defect absorption, interacting coarse conditional response and physical reconstruction are not solved.
