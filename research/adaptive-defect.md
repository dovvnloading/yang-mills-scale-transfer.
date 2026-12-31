# Adaptive block growth: a boundary-uniform excess-field tail for a fresh Wilson fibre

**Status:** draft handwritten analytic argument for the actual four-dimensional SU(2) Wilson measure in the canonical straight-path fibre, with separately verified finite geometric and discrete arithmetic ingredients. The result removes the clean-collar assumption of the preceding local defect estimate for a specific excess-field event. It does not prove a full conditional spectral gap or arbitrary coarse-field mixing.

## 1. Replace a pointwise clean collar with an aggregate energy comparison

Fix coarse products V, and use the canonical tree/pivot gauge of [buffered-transfer.md](buffered-transfer.md). Write d_e=|U_e−R_e(V)| and c_p=|P_p(R(V))−1| for fine link deviations from the reference and reference plaquette curvature, respectively. Fixed links have d_e=0. For an arbitrary nonempty set A of free links, let P_A be the distinct plaquettes incident to A, and T_A the distinct plaquettes used by the adjacent swaps for links in A (as in [local-defect.md](local-defect.md)). Define

```
E_A = Σ_(e∈A) d_e²,
B_A = Σ_(e∉A, e belongs to P_A ∪ T_A) d_e²,
C_A = Σ_(p∈P_A ∪ T_A) c_p²,
S_A(U) = (1/2) Σ_(p∈P_A) |P_p(U)−1|².
```

Here B_A depends only on the complementary free variables and V, and C_A only on V. None of these definitions assumes that A is connected, or that the boundary of A is small in any pointwise norm.

Summing the path comparison only over A gives E_A ≤ 20 Σ_(p∈T_A)|P_p(U)−1|². Consequently
```
S_A(U) ≥ E_A/40 − (1/2) Σ_(p∈T_A\P_A) |P_p(U)−1|².
```
In the last sum all links are outside A. By telescoping products and Cauchy–Schwarz on five terms,
```
|P_p(U)−1|² ≤ 5 [c_p² + Σ_(e∈p) d_e²].            (1)
```
The inverse on a backwards link preserves the chordal distance. This estimate is valid for arbitrary noncommuting links.

At fixed exterior, compare to any configuration Ũ that changes links in A to within chordal distance η of their references while leaving all others unchanged. Use (1) to upper-bound S_A(Ũ). The key bookkeeping is that T_A\P_A and P_A are **disjoint** plaquette sets. In the difference S_A(U)−S_A(Ũ), their coarse-reference terms together charge each c_p² only once. Their exterior-link terms together charge any positive exterior link at most six times, **not** twelve, since a positive link is in only six elementary plaquettes. The comparison interior terms also appear at most six times per link. Thus

```
S_A(U)−S_A(Ũ) ≥ E_A/40 − 15 B_A − (5/2) C_A − 15 |A| η².     (2)
```

This is a pointwise deterministic reset bound over a product comparison ball, not a probabilistic invocation of the small-curvature Hessian theorem. It allows even badly frustrated exterior links if their aggregate cost relative to the interior energy is sufficiently small.

Suppose E_A≥r² with 0<r≤1, B_A≤E_A/2400 and C_A≤E_A/400. If |A|η²≤r²/2400, all three error terms on the right of (2) are bounded by E_A/160. As 1/40−3/160=1/160, the reset gap is at least E_A/160. These deliberately conservative constants are exact scalar inequalities checked separately.

## 2. A large enough cube always contains a suitable relative shell

Let x be a fine tail and suppose at least one free link with tail x has d_e≥r. Let A_j comprise every free link whose tail is at periodic sup-norm distance at most 2j from x. Denote E_j=E_(A_j); it is nondecreasing and E_0≥r².

Every incident plaquette has all its link tails within one lattice spacing of its given link tail. Also, each adjacent swap and its prefix path stay in the lifted local [0,2]^4 cell relative to the anchor (the finite certificate checks the supporting edge tails). Since the original tail has parity in {0,1}⁴, every link tail in T_A lies within sup-norm distance two of some tail in A. Thus the entire free collar of A_j lies in A_(j+1); fixed link deviations are zero. In particular
```
B_(A_j) ≤ E_(j+1)−E_j.                              (3)
```
This is exact on even periodic tori; use the periodic distance and allow a region to fill the torus. No injectivity of a large lifted cube into a smaller torus is needed for (3).

If B_(A_j)>E_j/2400 at every step j<J, then E_(j+1)>(1+1/2400) E_j throughout. Every group of 2400 such steps at least doubles the energy (Bernoulli's inequality, or sum the increments each bounded below by the initial energy/2400). Thus when J=2400k,
```
E_J > 2^k r².
```
But each free link has d_e²≤4, there are at most four such links per site, and A_J tails fit in a lifted side-W box with W=4J+1. Therefore
```
E_J ≤ 16 W⁴.
```
Choose any k with 2^k r²>16(9600k+1)^4. Such a finite k exists, independent of N and β. For example, put m=ceil(log₂(1/r)), k=128+8m. Then r≥2^(−m), W=9600k+1≤2²¹(m+1)≤2^(21+m). Therefore the lower bound 2^k r²≥2^(128+6m) is larger than the upper bound 16W⁴≤2^(88+4m). The discrete multiplication and shell-growth arithmetic are independently checked, including an integer-sequence doubling lemma in Lean. It follows that for some j<J,
```
E_j ≥ r²,       B_(A_j) ≤ E_j/2400.                 (4)
```
The shell is chosen from a deterministic finite nested family; its location depends on the configuration. **No pointwise cleanliness is needed anywhere in that shell.** The constants are large: for a fixed small r the required maximal side W can be in the millions of fine lattice steps. This is a qualitative boundary-uniform mechanism, not an efficient numerical block size assertion. As r decreases, W grows only logarithmically in 1/r.

## 3. Conditional excess-tail theorem, including arbitrary fine exterior

Let C_* = C_(A_J), and let M=4W^4 be an upper bound on every |A_j|. Define the **local excess event** at x
```
L_x = {E_0 ≥ r² + 400 C_*}.
```
The event counts deviations exceeding a coarse-reference curvature allowance without forbidding coarse sectors. The baseline is fixed by V; it can be large. In particular a high curvature sector is not automatically declared controllable.

On L_x, the argument above finds some j<J with (4), and monotonicity of the plaquette sets gives C_(A_j)≤C_*≤E_j/400. Set η=r/(50M), so that |A_j|η²≤r²/2400. Fix a deterministic j and condition on V and all free links outside A_j (arbitrarily rough). Let L_j be the event
```
E_j ≥ r² + 400 C_*,      B_(A_j) ≤ E_j/2400.
```
It is **not** necessary for L_j or the selected radius to be measurable in the complementary variables. At every configuration in the event, (2) compares its action to *every* member of the product comparison ball (whose centre depends on V but not on the updated variables). The action gap is at least r²/160, irrespective of the complement. The conditional law on A_j has product Haar baseline by the exact canonical disintegration and Wilson action restricted to P_A. The product comparison ball has Haar measure at least (η³/24)^|A_j| as in PR #7. More explicitly, if S_min is the infimum of S_A on L_j, then the supremum of S_A over the comparison ball is at most S_min−r²/160; dividing the corresponding bounds on unnormalized integrals gives

```
μ(L_j | V,z_(A_j^c)) ≤ (24 η^(−3))^M exp(−βr²/160).
```

Choose a deterministic larger translated cube C_x of side n'≥W containing A_J (and take N≥n', as for the normalized translated cube form). By tower conditioning, the same uniform bound holds conditional on V and z outside C_x for each deterministic j. A union bound, using L_x⊂∪_(j<J)L_j, proves

```
μ(L_x | V,z_out(C_x)) ≤ q(β,r),
q = min(1, J (24 η^(−3))^M exp(−βr²/160)).           (5)
```

This is an actual nonabelian Wilson conditional *excess-field* bound that holds for **every fine exterior** in the canonical fixed-fibre variables. It is uniform in volume and V; V appears in the definition of the excess through its local curvature allowance. It differs fundamentally from the earlier six-staple negative control: the update cube contains the chosen growth region rather than forcing a badly surrounded link to update alone. It requires n' large enough and does not assert strong spatial mixing or a full cube spectral gap.

For any f with k=f−Qf, the conditional projection calculation from PR #7 gives

```
E[k² 1_L_x] ≤ 2 E Var(k|V,z_out(C_x)) + 2 q ||k||².   (6)
```

Unlike the earlier dense-region estimate, (6) applies to isolated, sparse or moderately surrounded **excess** links at x without assuming a clean collar or a special cluster decomposition. The averaged density of these events has the weighted bound
```
E[k² N^(−4)Σ_x 1_L_x] ≤ 2(n'/N)^4 Φ_full + 2q||k||². (7)
```
Here the cubes are deterministic translates of a fixed larger cube; we never replace Φ by a configuration-dependent update form. The tower step across the deterministic choices is essential. For a **single named seed** one can do better than paying the entire lattice normalization. Whenever n'>4J and n'≤N, at least (n'−4J)^4 translated cubes contain the fixed family A_j (their containing box has width 4J+1). Apply (6) to each of these cubes separately and average:
```
E[k² 1_L_x] ≤ 2 (n'/(n'−4J))^4 Φ_full + 2q||k||².
```
For n'≥8J the energy coefficient is ≤32 independent of volume. Counting a lattice-wide union still loses a volume factor. The remaining full variance problem is to find a local variance decomposition charging the density of such excursions, and the coarse-reference curvature allowance, rather than the existence of any excursion anywhere. No such decomposition is assumed in (7).

## 4. A shrinking chart threshold is possible in principle

For fixed r the prefactor in (5) is huge but finite, and q→0 as β→∞. More usefully take r=β^(−α), 0<α<1/2, in the sufficient construction k=128+8 ceil(log₂(1/r)). Then
```
W = O(log β),   M = O((log β)^4),   log(1/η) = O(log β),
log[J(24η^(−3))^M] = O((log β)^5).
```
Consequently the exponent β r²=β^(1−2α) dominates the prefactor logarithm. In particular for α=1/4 the bound is eventually at most exp(−sqrt(β)/320), if the enclosing cube is large enough. No finite practical β threshold is claimed; the conservative constants greatly delay nontriviality. This does not use a Gaussian limit.

If a whole finite protected core has all of its translated local coarse-curvature sums C_* ≤ r²/400 (or tighter, depending on the desired threshold), one may apply (5) with threshold r/2 or a separately chosen radius to ensure its actual link deviations are small; a union bound gives uniform conditional core probability for cores with polynomially many tails in β and sufficient margin to the exterior. For example if C_*≤r²/1600, choose the construction at r/2 and impose that budget on its slightly larger A_J. If E_0≥r² then E_0≥(r/2)²+400 C_* on this budget. This simplifies the threshold logic and yields a uniform tail for any bad core tail. The bound gives no direct total variation or maximal L² comparison of two different conditional laws; that requires a separate estimate on the response of the restricted distribution.

The earlier dyadic growing-volume real-plaquette moment bound in [PR #3](https://github.com/dovvnloading/yang-mills-scale-transfer./blob/47b65dbd3449f849f7fc4a72b75d325327ae3eb8/research/weak-variance-window.md) also gives an **unconditional** check on the size of the curvature charge in its stated regime. There are at most 12M reference plaquettes in P_(A_J)∪T_(A_J), each either identity or a coarse plaquette repeated by the reference lift. Each coarse plaquette is a four-fine-plaquette detour; its distance squared is at most four times the sum of their squared distances. If C_*>r²/400, some reference plaquette has squared distance >r²/(4800M), hence some one of its four fine plaquettes has distance squared >r²/(76800M). From the draft's bound on E exp(β|P−1|²/4) we obtain
```
P(C_*>r²/400) ≤ 48M exp(K_N(β) − βr²/(307200 M)).
```
For r=β^(−1/4) this tends to zero in the regime N dyadic, N≥max(16,log β), with constants independent of N (provided the tail event uses the stated local region). But, crucially, it is only an unconditional probability over coarse sectors, not an operator bound for tests localized inside those sectors. Such localization remains an open obstruction. No inference about the recursively blocked laws is taken from this fresh-Wilson estimate.

## 5. Relation to the existing negative controls

PR #7 found six constrained-fibre staples that favour −1 while the nominal reference is +1. In that exact configuration, the targeted link by itself has action zero when at −1; rescue by a boundary-uniform *single-link* tail is impossible. Our independently replayed adaptive check includes that link and all its six frustrating exterior signs. At radius j=0 the aggregate collar is too costly. At j=1 the grown block contains all seven negative links, has B=0, and resetting the block has strictly positive action gain. The single-link reset raises action by 12, while the grown j=1 region has E=28, B=0 and reset improvement 48 on each of N=4,6,8. An independent aggregate-collar fixture at N=8 has E=5872, B=4/5 and exact reset improvement 21916/5 despite its nonzero exterior deviation. This illustrates the shell mechanism on explicit adverse-boundary configurations, not an estimate of actual dynamics.

See also the discussion of frustrated exteriors and conditional large-field response in [Bhattacharjee et al., v7, printed pp. 214–215 and 224](https://hexagonmath.org/pdf/2610.00341v7#page=214). The present estimate uses an adaptive surplus-of-energy test in a canonical fibre with fixed coarse products. It does not establish the paper's full conditional mixing estimate or imply that its large-field analysis is complete.

## 6. From a protected small-field core to conditional total variation mixing

There is a further consequence that does not require differentiability of the observable being compared. It uses the restricted gradient-covariance bound of PR #6 together with a conditional smoothing step. This gives conditional **total variation (TV)** of a small protected core for good coarse data, not the full interacting fibre estimate.

Let B be a translated fine cube of tails of sup-radius L≥4 about x (assume the required larger cubes fit in the torus), and A_0 the at most four free links at x. Work in the same Cartesian chart box K per inner link as PR #6, with a=1/65536. Fix V, and first consider two arbitrary fine exterior collars of B (all free links within sup-distance two of B) that lie in their chart boxes. Assume all the relevant reference plaquettes in P_B∪T_B have chordal curvature ≤δ/2, where δ=1/2048. Fixed and interpolated exterior links then satisfy the local small-curvature hypotheses in PR #6 §6, throughout the entire product chart of B. Interpolate the two sets of exterior chart coordinates linearly along t∈[0,1]. These chart boxes are convex and the per-link coordinate speed is at most 2sqrt(3)a<1. Far exterior links outside that two-site collar are immaterial to the conditional law on B. Write ν_t for the restricted Wilson law inside B during this interpolation.

Choose any bounded measurable test F of the free central links A_0. The conditional prediction u=E_(ν_t)[F|u_(B\A_0)] depends only on the free neighbors of A_0 sharing a plaquette (at most 4·18=72), by the exact plaquette-local density and the product restriction. Despite F being merely bounded, this conditional prediction is differentiable in its neighboring Cartesian chart coordinates: differentiate the finite normalized integral over the central link boxes. For a unit tangent direction of any neighboring free link, the local action derivative has magnitude at most 6 sqrt(4/3) β < 12β (one factor differentiated per each of six plaquettes; no derivative of the Haar penalty of A_0). Differentiating the normalized integral gives conditional covariance of F with this log-density derivative, so
```
||∇u||_(L²(ν_t)) ≤ 24β sqrt(72) ||F||_∞.
```
The derivative in non-neighbor coordinates is exactly zero. This step is why one need not assume a gradient of an arbitrary TV test exists.

Let s_t=∂_t H_t denote the change of the negative log density on B due to exterior interpolation (its additive normalization can be ignored). Its variable-dependent part is supported on inner free links sharing a plaquette with the exterior of B, in the one-site inner boundary layer. Its gradient is bounded by 24β per inner free link: for a plaquette, mixed differentiation at an inner and exterior link uses at most one product of their first derivatives, each of norm ≤sqrt(4/3); a given inner link has six plaquettes with at most three other links each, and exterior speeds at most one. The Haar term inside B is independent of the exterior. Thus
```
||∇s_t||_(L²(ν_t)) ≤ 24β sqrt(M_B),     M_B=4(2L+1)^4.
```
Since the score is measurable off A_0, Cov(F,s_t)=Cov(u,s_t) by the tower property. The two gradient supports are separated by at least L−2 in the shared-plaquette graph: each step moves link tails by at most one and the central neighbors are at distance at most one from x. Differentiation under the integral over the fixed finite chart box, followed by the restricted nonlinear covariance estimate (F) of PR #6, gives
```
|∂_t E_(ν_t) F| = |Cov_(ν_t)(u,s_t)|
 ≤ 92160 β sqrt(72 M_B) exp(−(L−2)/400) ||F||_∞.
```
Integrate over [0,1]. Taking the supremum over indicators F shows that the two **central marginal laws of the restricted interacting boxes** differ in TV by at most the displayed bound (capped at one). No Gaussian assumption or TV test gradient norm is hidden here.

Now remove the assumption that the actual fine exterior is clean in a *larger* enclosing cube. Take r=β^(−1/4) and choose β≥240 large enough that 2r²≤a² and r/20≤δ/2. Use the construction of §3 with radius W(r). Let B^+ consist of the two-site extension of B. Suppose the fixed coarse configuration satisfies for every tail y in B^+
```
C_*(y;r) ≤ r²/400,
```
where C_*(y;r) is the reference-curvature sum of the corresponding largest adaptive region about y. This is a **coarse-data assumption**. It also guarantees the reference-plaquette premise for B, since every relevant plaquette of P_B∪T_B belongs to the set for a varied link tail in B. Choose a deterministic enclosing cube C so that every adaptive update cube about every y in B^+ fits inside C. The required margin is O(log β); it is large in explicit constants but independent of the ambient volume.

For either of two arbitrary fine exterior conditions outside C, (5) and a union bound show that the probability of any free link of B^+ lying outside its chart box is at most
```
ε = min(1, (2L+5)^4 q(β,r)).
```
Indeed a link outside its positive chart box has d_e≥a (up to its boundary, which has zero conditional Haar-density mass); its site's E_0≥a²≥r²+400C_*. By tower conditioning the bound (5) for the deterministic cube about that site is valid at the larger exterior as well. This does not miss an anti-aligned link, since its chordal distance is at least sqrt(2). When B^+ is good, the conditional law on B given its complement and this event is exactly the restricted chart law with a clean interpolable collar. Consequently the central marginal conditioned on the good event is a mixture of restricted central laws with diameter bounded by the preceding TV estimate. The unconditioned central marginal differs from the conditioned one by at most ε. For ε<1, comparing the two arbitrary outer boundary conditions gives
```
TV(central marginal under exterior 1, central marginal under exterior 2)
 ≤ 2ε + 92160 β sqrt(72 M_B) exp(−(L−2)/400).       (8)
```
The upper bound can of course be capped at one (and if ε≥1 we use the trivial bound only). All estimates are for the fresh-Wilson **canonical fibre at fixed V**, free-link central observables, and the stated local coarse curvature assumptions. This does not identify the unconditioned coarse prediction fields.

With L=ceil(2000 log β)+4, (5) eventually has q≤exp(−sqrt(β)/320), and the second term of (8) is O(β^(−4)(log β)^2). The required enclosing cube size is O(log β), with conservative enormous constants. Thus we obtain a boundary-uniform, asymptotically vanishing **conditional central TV response** in the fresh fibre on coarse-good neighborhoods, without assuming the exterior fine configurations are small or smooth. This is stronger than the preceding smooth-test localization and applies to arbitrary bounded functions of the central free links. It is not yet a Dobrushin–Shlosman contraction: uniform TV of one protected core does not bound the complete influence of a change in one exterior link, and no global extension to all coarse curvature sectors or iterated blocked laws is shown. In particular (8) does not imply a positive physical spectrum or the unrestricted all-L² split.

## Validation boundary

- AdaptiveDefect.lean checks local path-tail geometry, exact reset/margin constants, the terminating growth arithmetic and integer-sequence shell growth. The real configuration energy comparison, conditional probability/operator statements, and central TV comparison remain analytic handwritten arguments.
- `python -O research/check-adaptive-defect.py` independently checks exact integer-quaternion reset comparisons at random nonflat reference fields, exact replay of the dirty-boundary fixture and its grown block, an aggregate collar with nonzero exterior deviation, and rational shell-growth tests. On a separate one-link truncated-density quadrature, the derivative of a bounded indicator mean agrees with its conditional score covariance (approximately 3401.5688; relative discrepancy 4.68×10⁻¹²), independently exercising the smoothing identity; this is not a TV or lattice simulation. The checks include 17 arbitrary-reference reset cases, three adverse-boundary grown regions, six rational radius certificates and a 20-step synthetic shell sequence. Removing the shell-energy cost from the independent reset inequality causes the exact fixture to fail under Python optimization. No Wilson Monte Carlo, finite-dimensional numerical solution of a physical Hamiltonian, or independently peer-reviewed theorem is claimed.
- Full unrestricted fibre gap, the interacting coarse-conditional boundary score, the weighted cost of high coarse curvature, actual iterated pushed-forward laws and coarse-start/physical reconstruction remain open.
