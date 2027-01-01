# The concrete all-L² closure interface for the fibre variance hypothesis

Status: analytic reduction and proof program, not a proof that the proposed sweep contracts. It is the next necessary integration after the [annular transport and weighted penalty](clean-collar-block-coupling.md). The previous research remains on the same PR.

## 1. Freeze the exact target

At fixed coarse products V, let μ_V be the **unrestricted** canonical SU(2) Wilson fibre with product Haar baseline on the free links and weight exp(−β S(U'(V,z))). For the side-m cube C_x of free-link tails use the conditional expectation projection P_x onto the exterior sigma algebra in L²(μ_V). Define
```
Φ_m(f|V)=m^(-4) Σ_(x∈Λ_N) ||(I−P_x)f||²_(L²(μ_V)),
F(V): Var_(μ_V)(f) ≤ C_F Φ_m(f|V) for every f∈L²(μ_V).
```
The goal is a finite constant independent of volume N and the relevant scale and coupling, on **almost every coarse sector** under the actual marginal with a uniform essential bound. It must cover the actual sequence of m in the transfer proof, not just a fixed small m or good V. For fixed finite parameters the positive density alone is insufficient: its resulting constants can grow with volume or β. This is exactly the starred (F) in buffered-transfer after canonical Haar disintegration; averaging over V is justified only after the uniform conditional result or a valid alternative joint inequality.

## 2. A concrete auxiliary update with correct normalization

This is an application of standard conditional product tensorization and sequential projection estimates, not a new generic theorem. Partition each circle into q=ceil(N/m) consecutive nonempty intervals of length ≤m, and translate that partition by s∈Λ_N. Their Cartesian products make q⁴ cells. Properly 3-color the cyclic adjacency graph of intervals (trivial for q≤2), take the product coloring in four dimensions, and hence use at most c=3⁴=81 colors. Distinct blocks of one color are separated in at least one coordinate by a nonempty intervening block. Because links in a common plaquette have tail sup-distance at most one, no plaquette contains free links from two same-color blocks. This covers torus seams and irregular last intervals.

For a color define Q_(s,c) to be the heat bath of the **union** of all its blocks, with V and its complement fixed. The exact conditional Wilson density factorizes over those noninteracting blocks, so the union update is a legitimate conditional expectation, not simultaneous independent updates of interacting blocks. The usual product variance inequality gives
```
||(I−Q_(s,c)) f||² ≤ Σ_(A in color c) ||(I−P_A)f||².
```
Each cell A is contained in the side-m cube with the same origin; enlarging updated coordinates increases conditional variance. Summing colors and averaging uniform offset s (each block origin translates uniformly) gives
```
E_s Σ_c ||(I−Q_(s,c))f||²
 ≤ (q⁴/N⁴) Σ_x ||(I−P_x) f||²
 = (mq/N)^4 Φ_m(f|V) ≤ 16 Φ_m(f|V).                 (LAYER)
```
This step has **no N/m loss**. It does not claim that small-cube energy controls larger normalized energy; it uses same-side-m covering and the actual conditional product rule. There are at most 81 projection layers per partition, even if there are many lattice blocks.

Take a proposed sweep of t shifted partitions, each offset marginally uniform (correlated shifts are allowed), with a deterministic or prespecified randomized color order. Let S_σ=Q_k ... Q_1 for the resulting sequence, k≤81t. Use a fixed finite t independent of N,m,β; alternatively any t with the final comparison constant still proved uniform. Each factor is an actual orthogonal conditional expectation, preserves μ_V and constants, and contracts L². S need not be reversible. S* S is positive and stationary; its norm loss is the energy relevant here.

For f centered in μ_V set
```
L_σ(f)=||f||²−||S_σ f||²=Σ_i ||(I−Q_i) Q_(i−1)...Q_1 f||².
```
The standard Gao sequential projection bound ([Gao, Thm 1](https://arxiv.org/abs/1410.5688)) gives L_σ≤4 Σ_i||(I−Q_i)f||². For clarity, its short Hilbert-space argument: put f_i=Q_i f_(i−1), r_i=f_(i−1)−f_i. Orthogonality gives Σ||r_i||²=L and <f,r_i>=<(I−Q_i)f,r_i>. Also 2 Re<f,f−f_k>=L+||f−f_k||². Summing and applying Cauchy–Schwarz gives L≤2 sqrt(L Σ_i||(I−Q_i)f||²), hence the stated bound. Therefore
```
D(f):=E_σ L_σ(f) ≤ 64 t Φ_m(f|V).                   (COMPARE)
```
This is the useful *exact normalized comparison* for the proposed auxiliary physical sweep. It remains valid for noncommuting layers; neither a finite-degree surrogate nor inspection of one state has been substituted for L².

## 3. The live mathematical target: absorb an exceptional error into actual dissipation

The remaining primary theorem is not another pointwise TV estimate. For some γ>θ≥0 and A≥0, uniformly in the required parameters and sectors, establish the inequality
```
E_σ ||S_σ f||² ≤ (1−γ+θ)||f||² + A D(f)          (SWEEP)
```
for every centered L² test. Equivalently a strict contraction modulo a **bounded multiple of actual sweep dissipation**. The correction can involve intermediate functions f_i, because D is precisely the sum of true intermediate layer energies; it need not be a bound on Φ_m(f_i), which can introduce an extensive loss. By rearranging,
```
(γ−θ)||f||² ≤ (1+A)D(f) ≤ 64t(1+A) Φ_m(f|V).
C_F = 64t(1+A)/(γ−θ).
```
This is the planned concrete bridge from successful conditional coupling plus exceptional-field energy to the exact F. A uniform positive margin γ−θ and bounded t,A are mandatory. No claim is made that the known annulus estimates already imply (SWEEP).

### A deterministic 16-offset repair-cover scaffold

The first geometric part of F-LAYOUT can be fixed now. Instead of a possibly tiny final cell, take the q=ceil(N/m) intervals to have balanced lengths ℓ=floor(N/q) or ℓ+1 (all ≤m). Let B be the set of interval-start sites on one circle, and d=floor(ℓ/2). For ℓ≥2, the shifted boundary set B+d has distance at least d from B: in each interval a shifted start lies d after its original start and at least ℓ−d before the next. This is periodic, including an odd q and an irregular balanced cell. If a tail y had distance ≤a0 to both boundary sets, the triangle inequality would give distance ≤2a0 between two of those starts. Therefore when 2a0<d, at least one of the shifts 0,d has its entire radius-a0 interval around y strictly away from the chosen partition boundaries. Taking the 16 product choices in four directions gives a containing cell for every deterministic repair cube of sup-radius a0, including its needed safety padding. A single global uniform shift s makes every one of these 16 offsets marginally uniform, as required by (LAYER).

For sufficiently large m, ℓ≥floor(m/2), so the construction accommodates any repair radius o(m); in particular the annular witness enclosure O(log(m+1) log β) in the intended large-width regime (provided it fits). This is **coverage, not a temporal repair theorem**. Schedule these 16 partitions (each with ≤81 color layers); t=16 is a concrete fixed comparison budget. One can choose a designated containing layer for every witness as a deterministic function of the global shift and its tail, not its random field values. If a weighted defect is evaluated at the state immediately before such a layer and the enclosing C_j is in its update set, the conditional rarity bound transfers by the tower property to that layer exterior, giving the weighted term in that intermediate layer energy. Multiple charges still need a bounded overlap and the time of the last refresh matters. A geometry cover alone does not ensure any collar remains clean after intervening updates.

This scaffold pins a candidate t and repair-cover geometry instead of leaving the auxiliary dynamics wholly existential. The next mathematical step is an explicit temporal/influence accounting of this schedule or a justified rearrangement; it must yield (SWEEP), not just geometric coverage.

### Localize error to orthogonal layer residuals, not global tests

This is an additional exact bookkeeping interface to aim for in the missing all-L² comparison. At layer i with pre-layer function g_i=Q_(i−1)...Q_1 f, order its noninteracting cells A_1,...,A_v. Starting with the layer exterior field H, define G_a=H∨σ(z_(A_1),...,z_(A_a)). Then the conditional increments
```
d_(i,a)=E[g_i|G_a]−E[g_i|G_(a−1)]
```
are orthogonal in L², and their sum is g_i−Q_i g_i. Thus
```
Σ_a ||d_(i,a)||²=||(I−Q_i)g_i||²
Σ_i Σ_a ||d_(i,a)||²=L_σ(f).
```
If the actual coupling/conditional projection argument can localize each exceptional error to a designated cell increment, rather than to the full f or g_i, it is enough to prove the intermediate estimate
```
E_σ ||S_σ f||²
 ≤ (1−γ+θ)||f||²
   + C E_σ Σ_(i,a) Σ_j u_(i,a,j) E[d_(i,a)² 1_(E_(i,a,j)) | V],     (LOCAL-ERROR)
Σ_j u_(i,a,j) ≤ U uniformly; u≥0.
```
Here the E events and coefficients are to be derived from the actual influence calculation, not chosen after seeing f. Since each indicator is ≤1, the sum is ≤U D(f) without counting the number of cells. This gives (SWEEP) with A=CU. Stronger local conditional weighted penalties can improve the error further if the comparison requires them, but not at the cost of a whole-block or whole-lattice multiplier.

This makes a real difference from charging each affected cell the whole f². On a product law the sum of individual heat-bath energies can be as large as the number of cells times the union energy (take a product of mean-zero signs). The orthogonal increment sum has exactly the layer energy and no factor of the number of cells. The missing estimate is **LOCAL-ERROR itself**: we must derive this localization from the actual joint transport/conditional projection and time ordering, not infer it from the algebra or from typical-state coupling. If it cannot be derived, choose another all-L² route. This gives an explicit first theorem to pursue rather than a request for generic rare-event absorption.

### A repair comparison that survives event selection

The expose/repair ordering needs a stronger condition than geometric containment. Work at fixed V, one color layer, exterior H, and its genuine conditional product law. Let the cells be revealed in order, with increments d_a as above. If a deterministic witness E is wholly supported in a strictly later cell and P(E|H)≤p, independence gives E[d_a² 1_E]≤p E[d_a²]. This cannot be inferred for the current or an earlier revealed cell: even for independent cells, d_a=1_E times an independent fair sign has all its energy on E (the sign can live in the current cell alongside the witness). Two opposed reveal dependencies cannot both use the later-cell rule. Track the actual exposure of every witness, not just its spatial location.

There is an exact alternative for same-layer **common-prefix paired refreshes**. Given H and the previously revealed cells, draw a pair (X_a,Y_a) of current cell values by any conditionally exchangeable coupling with the actual single-cell conditional law as each marginal. The pair may depend on all earlier randomness, provided exchangeability and the marginal law hold conditional on that enlarged past. Continue the original reveal with X_a. Write F_(a−1) for this past (including H) and define
```
e_a=d_a(H,X_<a,X_a)−d_a(H,X_<a,Y_a).
```
Both residuals have the same unconditional squared norm, equal to ||d_a||²; the past may influence the coupling but not its marginals. Hence Σ E[e_a²]≤4||(I−Q_i)g_i||². If an exceptional indicator W_a is a symmetric function of the two current draws given the past (for instance, a fixed repair witness occurs in at least one draw), W_a e_a is antisymmetric and has conditional mean zero. The selected increments remain orthogonal even though the indicator was determined after drawing the cell:
```
E |Σ_a W_a e_a|² = Σ_a E[W_a² e_a²] ≤ 4||(I−Q_i)g_i||².   (PAIR)
```
No factor of the number of cells and no small-event premise is needed in this case. The same bound holds for predictable W_a with |W_a|≤1 by conditional mean-zero. This is ordinary martingale orthogonality, applied here to exactly the cell increments of the stationary Wilson layer. It is not a statement about arbitrary pairs having different repair exteriors or different prefixes.

For nonsymmetric post-selection, a separate useful sufficient criterion is an actual conditional budget. Set b_a=E[W_a e_a|F_(a−1)], M_a=W_a e_a−b_a, p_a=E[W_a²|F_(a−1)] (|W_a|≤1). If Σ_a p_a≤B almost surely, conditional Cauchy–Schwarz gives
```
E|Σ_a b_a|² ≤ B Σ_a E[e_a²],
E|Σ_a M_a|² = Σ_a E[M_a²] ≤ Σ_a E[e_a²],
||Σ_a W_a e_a||² ≤ 4(1+√B)^2 ||(I−Q_i)g_i||².             (BUDGET)
```
Indeed |b_a|≤√(p_a E[e_a²|F_(a−1)]), and the weighted sum is bounded by Cauchy–Schwarz pathwise before integration. This uses standard martingale transforms and compensators, not a novel inequality. A per-cell conditional probability bound q does not by itself give uniform B when the number of cells grows; the budget must be demonstrated in the actual comparison filtration. Symmetric selection avoids this drift altogether.

Adverse control: take n independent fair signs X_a, Y_a=−X_a, g_i=Σ X_a and W_a=1_(X_a=1). Then e_a=2X_a, E|Σ W_a e_a|²=n²+n, but layer dissipation=n. Thus even exact identical marginals and common prefix do not justify post-selected orthogonality. Symmetric selection or explicit control of the compensator is necessary.

**Next construction, not a claimed sweep theorem:** make the annular influence error a sum of these common-prefix paired residual differences (or another valid L² localization). Use a deterministic containing repair cell from the 16-offset cover; record its layer, fixed exterior, common prefix, actual history-conditioned marginals and the event-selection symmetry. If the two endpoints genuinely share the repair exterior, their exterior projection cancels. If they have different prefixes/exteriors, that cancellation or conditional exchangeability may fail; the annulus coupling alone does not give (PAIR). A selection based on later revealed results is not adapted and needs another argument. For each layer require a uniform coefficient in (PAIR) or (BUDGET) after all influence-pair aggregation, and only then sum layers (there are at most 81t). The missing operator decomposition and temporal ordering are still F-LAYOUT/F-SWEEP; this narrows the admissible construction without treating a typical-state screen as an all-L² proof.

### Quantitative conversion of a rough-sector obstruction into an essential-uniform obstruction

For a later attempted falsification of F, a single fixed coarse sector with a certified small cube Rayleigh quotient need not be rebuilt on a positive-mass set from scratch. The common canonical free-link coordinates in buffered-transfer allow one to compare the two variances and every cube energy as projection minima. For sectors V,V′ let b=osc_z β(S(V′,z)−S(V,z)). The positive density ratio of μ_(V′) to μ_V on the common product Haar space has upper and lower bounds U,L with U/L=exp(b) (use essential extrema). For any nonconstant f in L², the variance infimum over constants and each cube energy infimum over functions of the same exterior z both lie between L and U times their counterparts. Thus
```
exp(−b) R_V(f) ≤ R_(V′)(f) ≤ exp(b) R_V(f),
R_V(f)=Φ_m(f|V)/Var_(μ_V)(f).
```
This is the bounded-density perturbation argument applied to the cube conditional form, not a new general Poincare principle. In the canonical representation changing V at fixed z changes only coarse-path pivot links; each pivot is in at most six plaquettes and normalized SU(2) trace is 1-Lipschitz in its quaternion chordal displacement, even for inverses. Telescoping plaquette products gives b≤12β Σ_pivot d_chord(V,V′). The open ball of summed pivot displacement < log(2)/(12β) therefore retains a Rayleigh quotient within factor two. Its coarse marginal mass is positive because the Wilson coarse density is positive against product Haar. A sequence of certified point-sector quotients tending to zero at admissible sizes would refute the essential-uniform F even if these neighborhoods have vanishingly small mass. No such Wilson witness is established here; this comparison supplies only the continuity step, does not eliminate coarse roughness, and cannot turn a toy discrete or numerical example into a refutation.

### Research tasks that can close this interface

1. **Repair layout and actual dynamics.** Choose a finite family of shifted/color sweeps. For every influence pair, locate the deterministic containing repair update C_j (the disjoint-witness enclosure of overspoiled-annulus §6) inside a block of a designated layer, away from that repair block's outer boundary when the tail proof needs margin. Track the time at which a collar was last refreshed, any later overwritten fields, and which conditioning sigma algebra survives. Prove all layer kernels have their original stationary law. A redraw of the halo while restoring its old coordinates without the correct joint law is not allowed.
2. **Good conditional transport to an all-L² bilinear or norm estimate.** Use the annular joint coupling on eligible histories to bound the residual dependence across the sweep. Produce a real operator inequality involving conditional variance or D(f), with the error expressed by local weighted events on the relevant intermediate f_i. It is not sufficient to obtain a warm-start TV bound, a mean Hamming contraction under stationarity, or another smooth-test covariance estimate. Coupling with stationarity ([Hayes and Vigoda](https://arxiv.org/abs/math/0610188)) has its own hypotheses and is not by itself the needed all-L² result.
3. **Charge exceptional paths only once.** Match each exceptional event to its deterministic repair update, apply the conditional weighted defect on the appropriate intermediate function, and prove the sum of charged update energies is bounded by A D(f) with bounded overlap independent of N and m. Prove the residual coefficient θ is strictly less than γ, including multiplicity of affected blocks and boundary witnesses. An error of the form small probability times a global union over all sites, or Φ_m(f_i) times an uncontrolled number of blocks, is a failed attempt.
4. **Coarse rough sectors.** First prove the above on the actual fixed-V locally coarse-good regime where the annular method applies. Then eliminate the local reference-curvature premise for almost every V with uniform bounds, or falsify F for this blocking. This is an independent hard problem: a coarse-measurable event cannot be erased by a fixed-V fine heat bath. A counterexample at a single measure-zero V must be extended to positive-marginal-mass nearby sectors, or demonstrate the needed essential supremum obstruction by continuity. If full F fails, consider a joint coarse/fine split charging the rough-sector contribution to original E'_m with a summably small transfer loss; do not hide that extra term in C_F.

### Decisive negative control for the research plan

For a generic reversible Markov kernel with a rare sticky state, favorable typical-state contraction does not bound its gap. Take three states with masses ((1−ε)/2,(1−ε)/2,ε), move from the rare state to the two ordinary states with total probability d, and enforce reversibility, mixing ordinary states with the remaining probability. For f=1 on the rare state, E(f)/Var(f)=d/(1−ε) even as ε tends to zero. This demonstrates why the repair comparison must contain a true energy term for slow/rare tests and why the remaining (SWEEP) proof is substantive.

## 4. Scope and stop conditions

If a finite sweep layout cannot pay for all exceptional terms without growing overlap, change the layers or use a different all-L² comparison; do not keep refining the clean-case constant. If a genuine bad-coarse-sector bottleneck refutes uniform F for the specified block map, record the obstruction and change the split or map. A finite fixture or CI success cannot establish (SWEEP) uniformly. The subsequent full X and collective D estimates, effective-law iteration, coarse start and physical identification remain separate.

The [proof program](PROOF_PROGRAM.md) and [obligation ledger](proof-obligations.json) record the exact status and formalization sequence.
