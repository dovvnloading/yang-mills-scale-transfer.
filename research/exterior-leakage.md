# Exterior leakage: first four-dimensional control

Status: finite combinatorial and arithmetic certificates checked in Lean 4.37.0. The measure-theoretic argument below is a handwritten derivation, awaiting independent review and formalization. The Gaussian section is a diagnostic, not a result for the Wilson measure. No mass gap or novelty claim.

## The target

[Bhattacharjee et al., One Cube Estimate Implies the Yang–Mills Mass Gap, v7, Proposition 109 and Theorem 114 (PDF pp. 60–63)](https://hexagonmath.org/pdf/2610.00341v7#page=60) distinguish fibre coercivity (F), exterior information (X), and the sum of discarded exterior projections (D). Let C be the sigma-algebra of untouched coarse paths, F the fine exterior, and Q the projection on all coarse variables. For a coarse-measurable observable W let g = W − E[W|C], u = E[g|F]. The particular-observable leakage is t = ||u||²/||g||². It lower-bounds the squared operator norm in (X). Do not equate t with ||(I−Q)u||²/||g||², or with the multi-cube bound (D). For nested projections, the discarded ratio is at most t(1−t) by Cauchy–Schwarz, because <Qu,g> = ||u||². The mass-gap argument also needs separate fibre and collective-correlation estimates, coarse-start coercivity, and compatibility with the continuum reconstruction.

## Actual four-dimensional Wilson measure: a finite-volume analytic lower control

**Setting.** Take the 4-torus of fine side N=16, coarse side 8, b=2, fine cube side 4, coarse cube side 2. A positive link is assigned to a cube by its tail. The fine cube starts at (2,0,0,0). Straight coarse paths multiply successive two links starting at all-even sites. Let μβ have density exp(β S)/Z relative to product normalized SU(2) Haar, with S = Σp tr(U_p)/2 over the unoriented elementary positive plaquettes. This specifies the coupling convention. W is the normalized fundamental trace around the 2×2 square in the (0,1) plane at the origin, H the trace around its left 1×2 strip; loops have the usual inverse links on the reverse edges. The Lean file uses unoriented supports only for mod-two parity. The two right boundary links have tails (2,0,0,0), (2,1,0,0) and direction 1. They are the only links of W outside untouched coarse paths, and H belongs to the fine exterior.

**Claim (local strong-coupling lower control):** the following fixed-lattice estimate can in fact be made uniform over even fine torus sides N ≥ 16, by the local conditional argument in §4. For this named W at N=16,
```
liminf_(β→0+) ||Eβ[g|F]||² / (β⁴ ||g||²) ≥ 1/256,
g = W − Eβ[W|C].
```
In particular, leakage is nonzero for sufficiently small positive coupling. This is a lower control at strong coupling, not a weak-coupling or mass-gap estimate and not a contradiction of the existing strong-coupling upper bound. The finite certificate uses N=16; uniformity in N rests on the separate handwritten locality argument below.

### 1. Taylor coefficients and parity

For fixed finite volume, |S| ≤ 6N⁴. Taylor expansions in L∞ (including after conditional expectation under product Haar) have a uniform-in-conditioning but volume-dependent remainder. In products of normalized fundamental traces, multiplying any one Haar link by the central element −I changes the sign for each occurrence, regardless of orientation. If a link not used by any untouched coarse path occurs an odd number of times, the Haar conditional expectation given C vanishes. Such sign flips preserve C and Haar. For unconditional Haar averages all links must have even multiplicity; this is necessary, not sufficient.

To give W even multiplicity on both missing consecutive direction-1 links, each term must cover them. No single elementary plaquette can contain both. Up to order two in S, only pairs in the Cartesian product of the six plaquettes incident to each missing link can contribute. The finite certificate checks all 36 pairs:
- none has the parity required for E₀[W p q | C];
- exactly one has the parity required for E₀[W H p q]: the two elementary plaquettes filling the right strip. Repeated plaquettes cannot cover the two missing links, and the order-two factor 1/2 cancels the two orderings of the surviving pair.

Thus Nβ=E₀[W exp(βS)|C]=O_N(β³) (orders 0,1,2 vanish). Dβ=E₀[exp(βS)|C] is bounded below by exp(−|β|6N⁴). The conditional mean under μβ is Nβ/Dβ, so it is O_N(β³). Separately E₀[W H exp(βS)] has no terms through order one and its order-two term is the joint moment below. Z=1+O_N(β), which does not alter that coefficient.

### 2. Exact joint moment

Only the four plaquettes in the 2×2 patch appear in the surviving term. Unused 4D lattice links integrate out at Haar. In the planar patch choose a maximal tree consisting of horizontal edges and the left vertical column. By sequential Haar changes of variables, the four residual plaquette holonomies are independent Haar variables. Write the two left plaquette coordinates as A₀,A₁ and the right as B₀,B₁, with orientations chosen so that W=X(B₀A₀B₁A₁), H=X(A₀A₁), X(U)=tr(U)/2. Inverse conventions for the plaquette coordinates do not affect their real traces or Haar law. By centrality and Haar second moments, E[U X(U)] = I/4. Integrating B₀ and B₁ with their respective traces gives E[W H X(B₀) X(B₁)] = (1/16)E[H²]=1/64. Also E₀[W²]=E₀[H²]=1/4.

Independent check: unit quaternion coordinates identify SU(2) Haar with uniform S³. Averaging over the eight signed coordinate vectors exactly reproduces all moments of degree at most 2 (means zero, diagonal second moments 1/4, off-diagonal zero). Each of the four variables occurs with degree at most two in W H X(B₀) X(B₁), so the product quadrature is exact. The Lean file computes the 8⁴=4096 cases with integer arithmetic; totals are 64 (joint moment) and 1024 (the two second moments). The argument identifying these integrals is not yet formalized in Lean.

### 3. From moment to lower control

Eβ[W H]=β²/64+O_N(β³). Since |H|≤1 and Eβ[W|C]=O_N(β³), Eβ[gH] has that same expansion. ||g||² tends to 1/4 and Varβ(H) tends to 1/4. H is fine-exterior-measurable, and g has mean zero. The projection property and Cauchy–Schwarz yield
```
||Eβ[g|F]||² / ||g||² ≥ Eβ[gH]² / (||g||² Varβ(H)).
```
The quotient on the right divided by β⁴ tends to 1/256. The global Taylor argument alone is volume-dependent. The next section replaces it by a conditional expansion involving at most 144 plaquettes.

### 4. Uniformity in the volume by local conditioning

A global expansion in S would have a remainder growing with N. Instead, integrate a **fixed finite set of links** while conditioning on its complement. Let D_C contain every link in the union of the plaquettes incident to either missing right boundary link **except** those belonging to an untouched coarse path. Let D_J be that full union together with the supports of W and H and all four plaquettes of the 2×2 patch. Both contain the two missing links. The coarse exterior C is measurable with respect to the complement of D_C. The Lean certificate checks exactly 26 links in D_C and 37 in D_J, and 108 and 144 incident plaquettes respectively.

For D equal to either set, the Wilson conditional law of its links given all complementary links is the Haar product on D reweighted by exp(β S_D), divided by its conditional partition, where S_D sums only plaquettes touching D. Exterior-only action terms cancel. Thus |S_D| ≤ M_D ≤ 144, independent of volume or exterior configuration. Under Haar integration on D_C the same parity cancellation as in §1 is valid: every candidate pair has at least one odd link in D_C. Order zero or one fails on a missing right link. Conditional numerator for W is O(β³), uniformly in exterior data. Conditional expectation given C is then O(β³) by the tower property. Under Haar integration on D_J every candidate's entire support is integrated; the single surviving joint pair has all its factors inside D_J. Its moment is exactly 1/64 for each exterior configuration. Hence Eβ[WH | complement of D_J] = β²/64+O(β³), uniformly; integration preserves this expansion. W² and H² have Haar conditional means 1/4 for each exterior configuration (their complete supports are in D_J), so their actual expectations are 1/4+O(β) uniformly. The global mean of H is O(β) by the same argument, hence Varβ(H) = 1/4+O(β). Also ||g||² = Eβ[W²]−||Eβ[W|C]||² = 1/4+O(β).

For specificity the conditional numerator Taylor remainder through order two is bounded by (|β|M_D)³ exp(|β|M_D)/6 and the conditional denominator lies in [exp(−|β|M_D), exp(|β|M_D)]. These bounds justify the uniform O terms without any independence assumption about the exterior under the interacting measure.

For even N≥16 the local incidence pattern is identical to N=16: all relevant link and plaquette coordinates before periodic reduction lie in a fixed neighborhood with coordinate span strictly less than 16 (indeed between −2 and 4); reducing modulo such an even N preserves equality, parity of transverse coordinates, and membership in the cube with tails in [2,6)×[0,4)³. Therefore the same local sets, parity tests and counts apply; formalization of this general-N argument is deferred. The independent implementation checked N=16,18,20,24,32.

Combining the uniform estimates with §3 gives the stronger handwritten conclusion:
```
liminf_(β→0+) inf_(even N≥16) t_N(β)/β⁴ ≥ 1/256.
```
Here each t_N uses that torus's own exact Wilson measure and true coarse/fine exterior. This is a volume-uniform lower control at strong coupling for one named observable, not an upper bound on (X) or a weak-coupling obstruction. It does not establish H1, H2 or a physical mass gap.

### 5. Candidate exact leading coefficient, including the discarded projection

The one-loop lower bound above uses only H. The following direct expansion computes the complete order-two term of the fine-exterior conditional mean for the **same** witness and geometry. As in §4, the conditional integration arguments and Haar identities below are handwritten; Lean checks the finite support enumeration, oriented cycles, and exact basis arithmetic, not conditional probability theory.

Write P_F and P_C for conditional expectations under the actual Wilson law and Q for conditioning on all coarse paths. Let D_F be the fine-interior part of the union of edges of the twelve plaquettes incident to the two missing links. It contains 17 links, touches 75 plaquettes, and its complement contains F. Its conditional Wilson density is the localized one in §4.

The zero- and first-order terms of the numerator for W vanish because at least one of the two missing links is odd. In order two only the 36 candidate pairs need be examined. Exactly nine pass parity on D_F: each of the missing direction-1 links separately detours in one of the negative transverse directions (−0, −2, −3). For the other 27 pairs at least one odd integrated link remains, so their conditional Haar integral is identically zero. The factor 1/2 cancels the two orders in the Taylor expansion. All of the detour edges, and all W edges except the missing two, lie in F. The finite certificate verifies these nine pairs, the oriented reduced loops, and their distinct supports. Reduction removes consecutive inverse edges, in particular the cancellation when both detours choose the same direction.

For each surviving pair, orient its two plaquette traces so that the missing link U occurs as U⁻¹ (the trace of an SU(2) element equals the trace of its inverse). With X(A)=tr(A)/2, independent uniform SU(2) Haar satisfies
```
∫ X(AU) X(U⁻¹B) dU = X(AB)/4.
```
For fixed unit quaternions A,B this follows from the degree-two Haar coordinate moments: the two traces are linear in U and the coordinate covariance is I/4. The exact signed-coordinate basis check in Lean verifies the bilinear identity on all signed basis pairs, not the Haar measure itself. Cyclicity of trace puts each missing link at the end of the W word; the corresponding plaquette trace contains no other missing link. Integration therefore replaces the link by its three-edge oriented detour and multiplies the trace by 1/4. Repeating for the second link yields H_jk/16, where H_jk is the normalized trace of the resulting reduced exterior loop, and j,k range independently over the three transverse directions. Any other D_F link does not occur in such a term. Hence
```
Eβ[W | complement of D_F] = β² T/16 + O(β³),
T = Σ_(j,k) H_jk.
```
The error is uniform in the conditioned configuration and volume because |S_D_F| ≤ 75, the order-three numerator remainder has the bound in §4, and division by the conditional partition 1+O(β) preserves the order-two term. Since T is F-measurable, the tower property gives the same expansion for P_F W. By §4 P_C W=O(β³) uniformly, so u=P_F(W−P_C W)=β²T/16+O(β³) uniformly in L∞.

To evaluate the norm of T under μβ, note that every reduced loop is nonempty and edge-simple. Each H_jk has product-Haar second moment 1/4 by integrating any one link. Distinct loops have distinct mod-two supports, so their mixed product has zero Haar expectation by a central sign flip on a symmetric-difference link. These nine loops together use 19 exterior links touching 89 plaquettes; condition on their complement and apply the localized density comparison to T². Since |T|≤9 and the conditional Haar second moment is the same for every complement,
```
||T||²_β = 9/4 + O(β).
```
No independence of the interacting exterior is asserted. The uniform L∞ expansion for u and the earlier ||g||²_β=1/4+O(β) now imply
```
t_N(β) = ||u||²_β / ||g||²_β = (9/256) β⁴ + O(β⁵).
```
All nine loops have at least one link outside **all** coarse straight paths, not just the untouched ones. For each loop choose such a link. At Haar, its conditional mean given all other links vanishes. In the Wilson law the six incident plaquettes give a uniform comparison with Haar for that one link, so the same mean is O(β). Q is measurable with respect to the complement of that link, and the tower property gives QH_jk=O(β) uniformly. Thus Qu=O(β³). Orthogonality of conditional expectation in L²(μβ) yields
```
||(I−Q)u||²_β / ||g||²_β
 = t_N(β) − ||Qu||²_β / ||g||²_β
 = (9/256) β⁴ + O(β⁵).
```
The intersection patterns, orientations, assignment by tail, and even-coordinate path test are unchanged on every even torus side N≥16 by the local geometry argument in §4. All local density comparisons have bounded plaquette counts. Both error terms above are therefore claimed uniform in N, and the ratio of the discarded projection to the full leakage tends to one for this witness as β→0+, uniformly. This is an analytic candidate **for one observable**, not the full (X) norm or a collective (D) estimate. It neither extends to weak coupling nor proves a mass gap. The earlier lower coefficient 1/256 is recovered from the single detour pair in direction −0; it is one of the nine orthogonal terms. An independent signed-coordinate (unwrapped) link implementation checks the 17/75 and 19/89 counts and all nine oriented trace replacements on 108 deterministic exact rational unit-quaternion exterior assignments (85 with nonzero target). Run `python research/check-nine-detours.py`. These are finite arithmetic spot checks, not a proof of the geometric generalization or interacting Haar integrals.

## Four-dimensional Gaussian diagnostic (not a Wilson proof)

A separate model uses three independent components for each direction of a linear link field on the periodic N⁴ torus. Each component/direction has covariance (−Δ + m²)⁻¹; m=0 uses the zero-mean pseudoinverse. This is a gauge-fixed free-field surrogate, not the actual SU(2) measure or proof of its weak-coupling conditional laws. Straight-path coarse link values are exact sums along two fine links. Let p denote the coarse circulation in the 0,1 plane, one component; f=|p|² for three independent components. Condition on all unchanged coarse paths to define g=f−E[f|C], then project onto the fine exterior. No replacement of the true coarse exterior in this model by global centering.

Let v=Var(p), c=Var(p|C), d=Var(p|F), with d≤c≤v. For the quadratic witness, Gaussian conditioning gives
```
t_quad = [4(v−c)(c−d)+2(c−d)²]/[4(v−c)c+2c²].
```
Here c,d are conditional variances of the *scalar* linear circulation, not trace-variance estimates. The dimension factor cancels. The corresponding linear ratio is 1−d/c. The Gaussian covariance of coarse link sums is computed by Fourier aliasing; restricted inverses of the fine and coarse precision matrices yield d and c respectively. The fine m=0 conditional solve imposes the zero-sum constraint; two N=4 fixtures compare both against an independently assembled full covariance Schur complement to tolerance 10⁻⁸. The N=4 fixtures only validate the linear algebra, not valid paper-sized lattices. All N≥16 examples use n=2, b=2, n′=4, legal torus sizes for the geometry. Results are floating-point, not certified lower bounds with rounding control.

| Fine side | Cube origin | m | Linear t | Quadratic t |
|---:|---|---:|---:|---:|
|16|(2,0,0,0)|0|0.13207550|0.11504704|
|16|(1,0,0,0)|0|0.43363049|0.28662118|
|16|(1,1,0,0)|0|0.61456776|0.53190131|
|20|(2,0,0,0)|0|0.13237371|0.11530700|
|24|(2,0,0,0)|0|0.13248139|0.11540085|
|16|(2,0,0,0)|0.1|0.12057973|0.10482041|

Run `node research/gaussian-leakage.mjs` to reproduce all rows and validate the two small fixtures. A uniform overall covariance scale (e.g. 1/β) cancels in the ratio. The significant corner-placement ratio suggests a concrete geometry for further investigation; it does NOT establish a lower bound on Wilson leakage at weak coupling. Deriving convergence of the relevant conditional projections in the genuine gauge-invariant measure, including gauge and flat-holonomy modes, is a separate problem. An obstruction to small (X) alone would not automatically refute the full split inequality.

## Next attack

1. Formalize the Haar sign argument, conditional expansion and moment calculation using appropriate measure-theory foundations; keep the Lean-checked finite certificate distinct from this handwritten proof.
2. For the corner placement, construct a gauge-invariant fine exterior witness H in the actual 4D Wilson model. Since C is contained in F, center both W and H against C: g=W−P_C W, h=H−P_C H. For nonzero variances, the exact finite-volume bound is t ≥ |Eβ[gh]|²/(Eβ[g²] Eβ[h²]). First establish the asymptotics of these three conditional moments at fixed even N, including the flat-holonomy and gauge modes, or identify a cancellation that makes this witness ineffective. A positive lower limit would obstruct small (X) for this geometry at fixed volume; uniformity in N and consequences for the scale transfer would still need separate work. Treat the Gaussian data as a falsification heuristic only, not evidence for those asymptotics.
3. If (X) fails to become small, distinguish that from a failure of (D) or the full joint split. Seek a direct averaged energy estimate or a different blocking construction. The separate coarse-start hypothesis (H1) remains open.

