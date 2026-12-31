# A buffered energy transfer route and a uniform linearized fibre coercivity estimate

Status: exact path-reordering geometry with Lean-checkable finite certificate; handwritten group metric and operator arguments. The Gaussian fibre estimate is a result for the additive linearized model, not the physical Yang–Mills spectral gap or a proof of conditional mixing for the nonabelian Wilson law.

## Motivation

The scale-transfer argument in [Bhattacharjee et al., v7, Proposition 109 and Theorem 114](https://hexagonmath.org/pdf/2610.00341v7#page=60) loses a term controlled by the worst-case exterior-information constant (X). The candidate relative-cube calculation in draft PR #4 suggests that this constant for an unbuffered cube in a fresh Wilson law may fail to vanish at weak coupling. That does not by itself refute the full split inequality or the sequence of actual pushed-forward laws.

We take two concrete steps: (i) use a buffer and coarser conditioning to formulate a different sufficient energy bound with only a summable loss; (ii) give an explicit volume-uniform coercivity mechanism for the **linearized fibre** of the straight length-two blocking map. The latter yields exponential linearized conditional covariance decay even though the full free field is massless.

## 1. A buffered split using coarse-exterior conditioning

Let μ' be a gauge-invariant fine measure on a fine torus of side N=2L, c the straight length-two coarse path product map, μ_c=c_*μ', Q=P_{σ(c)}, and g=Qf, k=f−g. Retain the paper's normalized fine cube form `E'_n'(f)=n'^(-4) Σ_x ||f−P_{F_x}f||²`, where F_x is the fine exterior of a cube of side n'. Let n≥2 be the inner coarse cube side and r≥1 an integer buffer. Take n'=2n+2r, with the appropriate torus separation conditions as in the paper.

For each fine origin x, write it uniquely as x=2y−w−r·1 modulo N, where y ranges over all coarse origins and w∈{0,1}⁴. Let G_x be the information of the coarse paths outside the inner coarse cube of side n at y. Every fine tail of a path originating in the inner cube lies within the enlarged fine cube, with at least r−1 fine lattice spacings of buffer in each coordinate. In contrast to (X) in Theorem 114, we need not require G_x⊂F_x: instead allow an additional conditioning field `A` (common to both tests). For the canonical gauge interface below take `A=σ(T)`; one may also take the trivial field for an unaugmented physical test. Use
```
J_x = F_x ∨ G_x ∨ A,
H_x = F_x ∨ σ(c) ∨ A = J_x ∨ σ(c).
g_x = g−P_G_x g.
u_x = P_J_x g_x,  w_x=(I−Q)u_x,
S0 = Σ_x ||g_x||² = (2n)^4 E_c_n(Ff).
Φ(f) = n'^(-4) Σ_x ||f−P_H_x f||².
```
Here Ff is Qf expressed as a coarse function. The equality for S0 uses the 16 choices of phase w for each y; it does not compare an enlarged coarse region to the target. Conditioning on the buffer coarse variables may reduce the information provided by distant fine observations. Whether it actually does so in the Wilson fibre law is a substantive question.

Assume the following estimates for all relevant gauge-invariant real f:
```
(F)  ||k||² ≤ C_F Φ(f),
(X_buf) Σ_x ||u_x||² ≤ ε S0,
(D_buf) ||Σ_x w_x||² ≤ R Σ_x ||w_x||².
```
The second and third bounds need hold only for the jointly generated family g_x, not every arbitrary family of per-cube functions. For each cube, enlarging the conditioning from F_x to J_x can only decrease the conditional variance. Since Qk=0, P_G_x g is J_x-measurable and J_x⊂H_x, we obtain by orthogonal projection:
```
||f−P_F_x f||²
 ≥ ||f−P_J_x f||²
 ≥ ||g_x||²−||u_x||² + ||f−P_H_x f||² − 2⟨w_x,k⟩.
```
For example, the cross term is −2⟨P_J_x g,k⟩=−2⟨w_x,k⟩, and nesting gives ||k−P_J_x k||²≥||k−P_H_x k||²=||f−P_H_x f||². Sum over x. Pythagoras gives Σ||w_x||²≤Σ||u_x||². For any fixed α∈(0,1), Cauchy–Schwarz and Young's inequality give
```
2 |⟨Σ w_x,k⟩|
 ≤ 2√(R ε S0 C_F Φ)
 ≤ α n'^4 Φ + R C_F ε S0/(α n'^4).
```
Therefore the **buffered split sufficient inequality** is
```
E'_n'(f) ≥ (1−α) Φ(f)
  + [1 − ε(1 + R C_F/(α n'^4))] (2n/n')^4 E_c_n(Ff).
```
When the square bracket is positive, the split constants in the paper's convention may be chosen as
```
C_A = C_F/(1−α),
C_B = (n'/(2n))^4 / [1 − ε(1 + R C_F/(α n'^4))].
```
This is a conditional operator inequality specialized to a shifted buffered geometry, not a proof of its three hypotheses. It follows by the same kind of projection argument as Theorem 114; the differences are the augmented conditioning, the jointly generated family estimates, and allowing a fixed sacrificial fibre coefficient. In particular α=1/2 yields linear loss in ε rather than a symmetric square-root loss. For H2 as stated in the paper, C_A only needs to stay bounded. If C_F is uniformly bounded, R/n'^4 stays bounded, the buffer fractions r/n are summable, and the ε values are summable with the bracket positive, then the product of C_B remains bounded. For instance for doubling n and r=ceil(sqrt(n)), the geometric price (1+r/n)^4 is summable in the logarithm.

The original unbuffered per-cube leakage obstruction need not contradict (X_buf), because the target conditioning and the observation region have changed. The substantive missing step is to show that conditional fine information really decays across the buffer in actual interacting fibres, and that the aggregate discarded term is controlled. We must also check the size recursion in H2: if a larger fine cube at one step is the inner coarse cube at the next, the sequence of physical cube sizes is multiplied by (1+r/n) and remains bounded when the buffer fractions are summable. No coarse-start or continuum reconstruction conclusion follows without the other hypotheses.

## 2. Canonical two-cell gauge and an exact group metric estimate

Take even fine N≥4, with coarse anchors r(x)=x−(x mod 2) coordinatewise. Denote by P_x the canonical increasing-coordinate path of at most four positive steps from r(x) to x. Let U(P_x) be its holonomy. Gauge-transform U by g(x)=U(P_x), so g=1 at coarse anchors and the block products V=c(U) are unchanged. The tree edges in each block are those used to reach the vertices along their canonical path: one for each of the 15 nonanchor sites (the predecessor removes the largest nonzero parity coordinate).

For a positive edge e=(x,d), the transformed edge value is
```
U'_e = U(P_x) U_e U(P_(x+e_d))⁻¹.
```
Define a reference lift R(V)_e to be identity if parity_d(x)=0, and V_(r(x),d) if parity_d(x)=1. In the latter case the path from r(x) to r(x)+2e_d is the coarse straight path, and its holonomy is V at that anchor. This simply repeats the coarse crossing link over the eight transverse parity offsets. It is a reference, not a statement that the actual conditional measure is supported there.

To compare the two group values, reorder the steps of P_x followed by d. If parity_d(x)=0, the target is P_(x+e_d): move the final d left past the larger-coordinate steps. If parity_d(x)=1, the target begins d,d followed by the increasing remaining steps to x+e_d from its new anchor. Move both d's to the front. A single adjacent transposition of distinct directions is an elementary plaquette detour. For any bi-invariant metric on the group (including chordal distance for SU(2)), the distance between the two path products for such a swap is exactly the distance of that plaquette holonomy to the identity. Common prefix and suffix factors do not affect it. Thus if S_e is the multiset of plaquettes traversed by the prescribed reordering,
```
dist(U'_e,R(V)_e) ≤ Σ_(p∈S_e) dist(U_p,1).
```
The independent 64 parity/direction cases and the Lean certificate give at most six swaps per edge, and compute the weighted overlap
```
max_p Σ_(e:p∈S_e) |S_e| multiplicity(p,S_e) = 20.
```
The weight 20 is exact for the chosen sorting scheme, not claimed optimal for all schemes. To pass from the 64 local patterns to any even periodic N≥4, note every relative plaquette anchor has the same parity as its translated coordinate (translation by an even anchor), so each relative pattern contributes once to the count for a particular plaquette with the corresponding parity and plane. All relevant offsets lie in a fixed range and the periodic reduction preserves orientations; the sum is therefore volume-uniform. Cauchy–Schwarz on each edge gives the **nonabelian geometric bound**
```
Σ_e dist(U'_e,R(V)_e)² ≤ 20 Σ_p dist(U_p,1)².
```
This holds configuration by configuration, without the Gibbs law, small-field assumptions, or a statement about physical Poincaré. It only controls distance to this reference by the fine curvature. In an interacting fibre, even the reference need not minimize the action; this estimate alone does not prove (F).

## 3. Linearized Maxwell fibre coercivity and exponential covariance decay

For a real additive 1-cochain a with zero length-two coarse path sums, choose the same anchored tree gauge, a'=a+dφ with φ(x)=−Σ_(e∈P_x)a_e. The reference lift is zero and the elementary swaps are now exact sums of signed curls. Thus
```
||a'||² ≤ 20 ||da||².
```
The cochain a' vanishes on the 15 block tree edges and the four straight-path crossing edges per block. The remaining 64−15−4=45 coordinates per block freely parametrize the additive fibre modulo fine gauge transformations that vanish at anchors. In these coordinates the quadratic Maxwell action (one real component) is 1/2 ||D z||². Its Hessian K=DᵀD obeys
```
(1/20) I ≤ K ≤ 24 I.
```
The upper bound follows from four link terms per plaquette and six incident plaquettes per link. The lower bound is the geometric estimate. No global lattice-size factor remains; the fibre has removed the flat and gauge degrees which would give the full massless Hessian its nullspace. The Gaussian law on the free fibre has covariance β⁻¹K⁻¹. Since K couples links only if they share a plaquette, the norm-convergent expansion
```
K⁻¹ = (40/481) Σ_{j≥0} (I−(40/481)K)^j,
||I−(40/481)K|| ≤ 479/481 <1
```
implies for any disjoint link index sets A,B at graph distance ℓ (two distinct free link indices are adjacent if they share a plaquette),
```
||1_A K⁻¹ 1_B|| ≤ 20 (479/481)^ℓ.
```
Indeed every term of degree j<ℓ is identically zero between these sets; sum the geometric tail. The norm bound is for the whole off-diagonal operator, not only individual matrix entries. It is uniform in volume, with explicit conservative constants. This is a fibre covariance estimate for the actual local **linearization** of the Wilson action under the straight-path constraints, not the earlier independent scalar-link Gaussian surrogate. It does not imply the physical spectrum is gapped.

### Gaussian fibre cube-heat-bath coercivity

There is also an all-functions Poincaré conclusion in the **explicit gauge-fixed Gaussian fibre model**. Define the cube update to resample precisely the free fibre coordinates whose positive-link tails lie inside the cube, given all other free coordinates. This is a natural test form; an identification with the paper's full interacting gauge-invariant fibre dynamics still needs proof.

Write S_x for the free indices in a translated cube of side n', and define `Φ_G(f)=n'^(-4)Σ_x E Var(f|z_(S_x^c))` in the fibre Gaussian. Its conditional covariance at S_x is β⁻¹(K_SS)⁻¹; the mean shift from the fixed coarse variables is irrelevant. For any linear function f=aᵀz, the lower bound (K_SS)⁻¹≥I/24 and the fact that each free-link tail lies in exactly n'^4 translated cubes give
```
Φ_G(f) ≥ β⁻¹ ||a||²/24,
Var_G(f) ≤ 20 β⁻¹ ||a||²,
Φ_G(f) ≥ Var_G(f)/480.
```
The same inequality extends to every square-integrable f by Gaussian homogeneous chaos. In the centered first-chaos Hilbert space, conditional expectation onto the complementary Gaussian coordinates is an orthogonal projection P_x. On degree m≥1 homogeneous chaos it is the restriction of P_x^{⊗m} (as follows from the Hermite generating function). Since 0≤P_x≤I, we have I−P_x^{⊗m}≥(I−P_x)⊗I^{⊗(m−1)} on the full tensor space. Summing the first-chaos inequality and tensoring with identities yields the same lower bound 1/480 on every positive chaos. Orthogonality of chaoses then proves
```
Var_G(f) ≤ 480 Φ_G(f).
```
This constant is uniform in the torus and cube size. It is a rigorous consequence of the linearized fibre coercivity for the stated Gaussian block updates; no volume-dependent loss is required for this model. The interacting SU(2) fibre has curvature/nonlinearity; §6 explains why the canonical update is a sufficient test for the physical cube form without equating the unaugmented exterior fields. The coercivity estimate has not been carried over.

An additional Gaussian check makes the use of this estimate concrete. For additive block variables V and free fibre coordinates z, using the reference lift above the action is ||D z+E V||²/2, with E the curl of R(V). Each coarse link is repeated on eight fine edges and the full curl has norm at most sqrt(24); consequently ||DᵀE||≤24 sqrt(8). Conditional on V, z is Gaussian with mean −K⁻¹DᵀE V and covariance β⁻¹K⁻¹. For inner coarse V perturbations relative to fixed exterior V, the matrix DᵀE is supported near the inner cube. If the fine observations are far enough from that support (distance ℓ), the response M of their mean to V_inner has operator norm at most 480 sqrt(8) (479/481)^ℓ.

For a proper gauge-fixed Gaussian model in which the conditional inner coarse covariance is Σ and the far noise covariance is the corresponding principal block Γ of β⁻¹K⁻¹, Γ≥(24β)⁻¹ I. The squared canonical correlation between V_inner and far Gaussian observations is at most
```
24 β ||Σ|| ||M||².
```
This follows by the Schur expression with far observation covariance Γ+MΣMᵀ≥Γ. In a nondegenerate jointly Gaussian model, canonical correlation also controls the maximal centered L² correlation by Hermite expansion: the first-chaos contraction has singular values ≤1, and its symmetric tensor powers on higher centered chaos have operator norms no larger than the first-chaos norm.

We can supply a deliberately crude polynomial covariance bound for a **proper relative additive Gaussian conditional model**. Let the inner coarse cube be [0,n−1]^4 after translation and the padded box be [−1,n]^4. Perturb inner coarse link values while the outside link values are fixed, and gauge-fix the relative interior vertices with a forest as in the relative-cube calculation (direction 0 to its lower face, with relative gauge zero on all vertices touching fixed exterior links). For the perturbation, exterior links and these relative tree edges are zero.

A path of length at most 5(n+1) connects any box vertex to the all-minus-one corner along zero perturbation edges: remain outside using one exterior coordinate while moving the other coordinates to −1, then move the held coordinate; vertices on an inner lower face first take one incoming exterior edge, and fully interior free vertices first take their direction-0 tree path to that face. Hence any remaining inner coarse link value is a closed-loop sum along a path of length at most 11(n+1). In an auxiliary axial tree gauge on the padded box, each link value is a sum of at most 3(n+1) signed plaquette curls by the triangular recursion of the open-box partition argument. As loop sums are gauge invariant, each relative inner-link value is therefore a sum of at most 33(n+1)^2 signed coarse plaquette curls (repetitions allowed). Applying Cauchy–Schwarz, bounding multiplicities by the number of terms, and summing over at most 4n^4 coarse inner edges gives
```
||V_inner||² ≤ 4356 n^4(n+1)^4 ||D_c V||².
```
Here D_c is the coarse curl, applied to the perturbation. Every coarse plaquette curl is the sum of four fine curls over its 2×2 planar square by the additive telescoping identity, regardless of z. Distinct coarse plaquette squares of a given orientation do not reuse their fine plaquettes (and orientations are disjoint), so
```
||D_c V||² ≤ 4||D z+ E V||².
```
Minimizing the fine quadratic energy over z shows that the conditional coarse Schur precision on these relative inner coordinates is at least [17424 n^4(n+1)^4]⁻¹ I. Thus β||Σ||≤17424 n^4(n+1)^4, independently of N. Any flat/global gauge degeneracies of an unconditional additive Gaussian are immaterial in this proper conditional model: the relative coarse perturbation with zero exterior and relative gauge fixed has no zero curl except zero, by this inequality. The exterior is held fixed throughout.

In the additive canonical model, the far free coordinates in the test discussed in §6 differ from the deviation coordinates by the reference lift R(V), whose exterior values are fixed by G_x. Thus far observations in this model depend on the far fibre noise and mean response, plus these fixed values. The fine-link reference changes on the inner block footprint, and DᵀE extends that support by at most one plaquette step. For buffer width r as in §1 the free exterior index set is separated from this support by at least max(0,r−2) steps in the shared-plaquette graph. Thus in this specified relative additive Gaussian model the squared per-cube conditional correlation is bounded by
```
min(1, 24 ·17424 n^4(n+1)^4 ·(480 sqrt(8))² ·(479/481)^(2 max(0,r−2))).
```
The constants are loose, but a growing buffer r≈sqrt(n) gives summable loss for exponentially growing n. This establishes the mechanism for (X_buf) in the explicitly gauge-fixed linearized conditional model. The augmented observation-field interface is exact for gauge-invariant laws (see §6); bounding the conditional response under the actual nonabelian interacting measure remains substantial work. The separate relative estimate (D_buf) is not proved; §5 obtains a direct collective bound in this Gaussian model instead. No global Gaussian convergence from the Wilson measure is assumed.

## 4. Next target for the genuine measure

The local path-reordering estimate is valid for SU(2) before linearization, and it supplies a natural canonical fibre coordinate system with a uniformly coercive quadratic Hessian at a flat background. The next real task is to obtain an analogue of this conditional Gaussian localization with an L² operator bound for the interacting fibres of the actual blocked laws in the scaling window. Weak-coupling small local plaquette moments by themselves do not give uniform conditional convexity over rare large-field or topological sectors. A proof must account for these sectors and the exact augmented conditioning, as well as the collective discarded response. The paper's coarse-start hypothesis remains independent.

If such a bound is possible with summable ε and buffer fractions, §1 allows a scale transfer without demanding that the unbuffered worst-case leakage vanish. The conditional estimates, not the elementary algebra, are the central difficulty. In particular, the fibre inequality for all L² tests requires control in almost every coarse sector, not merely an average of the fibre constants (see §6).


## Verification

`FibreGeometry.lean` verifies all 64 local parity/direction patterns, the legal adjacent swap paths, all 96 total swaps across the table, and the weighted-overlap constant 20 over every relative parity and plane. It checks the exact Gaussian inverse arithmetic; the general periodic translation argument, group metric inequality, spectral theorem and conditional projection argument are handwritten. The local Lean 4.37.0 build passed 11 jobs. The proof of complete pattern-domain coverage is axiom-free; the two path-reordering/weighted-overlap declarations depend only on permitted standard axioms.

`python research/check-fibre-geometry.py` (NumPy, SciPy) independently enumerates complete periodic arrays at N=4,6,8; each maximum unweighted multiplicity is 8 and maximum weighted overlap is 20. It checks the nonabelian inequality on exact integer signed-coordinate unit-quaternion assignments (not a Wilson-law sample), and computes a numerical diagnostic of the linearized fibre Hessians. Observed extremal eigenvalues were approximately [0.117604,15.08013], [0.129379,15.08013], and [0.117604,15.08013] respectively at 720,3645,11520 free coordinates. These are numerical checks, not certified spectral extrema; the analytic interval [1/20,24] is the claimed volume-uniform geometric result.


## 5. Refinement: a boundary-shell score controls the collective response

The preceding Gaussian argument left the aggregate (D_buf) estimate unproved. In the explicitly gauge-fixed additive Gaussian model, there is a direct substitute: use the covariance score and its **exact boundary-shell support** instead of controlling normalized correlations between the w_x. This gives the needed collective bound for all L² functions in that model.

Use the same proper relative conditional Gaussian model as in §3. Split fibre variables into near z_N (free-link tails in the enlarged cube) and far z_F. For inner coarse perturbations v let B=DᵀE_inner; its support lies in the near set for buffer r≥2. Partition K into near and far blocks. Given v, the response M of the far mean is −(K⁻¹ B)_F and covariance Γ_F=β⁻¹(K⁻¹)_FF. Eliminating the near variables in K(K⁻¹B)=B yields
```
Γ_F⁻¹ = β(K_FF−K_FN K_NN⁻¹ K_NF),
Γ_F⁻¹ M = β K_FN K_NN⁻¹ B_N.
```
Because K is a shared-plaquette operator, each row of K_FN vanishes unless the far free edge shares a plaquette with some near free edge. The score matrix therefore has exactly this localized row support. The far observation's conditional covariance can be long range, but it does not spread the support of its inverse-weighted mean response.

Condition on the fixed coarse exterior G_x. Write Σ for the proper relative inner coarse covariance and denote the observed far vector by Y. The conditional prediction u_x(Y,G_x)=E[g_x|Y,G_x] has the Gaussian differentiation identity
```
∇_Y u_x = Γ_F⁻¹ M Cov(v,g_x|Y,G_x).
```
For bounded g_x, differentiate the normalized Gaussian likelihood; its log-derivative is Γ_F⁻¹ M(v−E[v|Y,G_x]). For arbitrary L² data use truncation and the derivative bound below on differences, then close the weak gradient in Gaussian Sobolev space. Since the posterior covariance is ≤Σ, Cauchy–Schwarz in the posterior law gives
```
||Σ^(-1/2) Cov(v,g_x|Y,G_x)||² ≤ Var(g_x|Y,G_x).
```
If the conditional Gaussian has support on a relative affine subspace, use its proper coordinates (or inverse on its range). Taking expectations with the bounds in §3,
```
E ||∇u_x||² ≤ (24β)² ||M||² ||Σ|| · ||g_x||²
            ≤ 576 β A_n m_r² ||g_x||²,
A_n = 17424 n^4(n+1)^4,
m_r = 480 sqrt(8) (479/481)^max(0,r−2).
```
The gradient is with respect to canonical free fibre variables (with V fixed, the observed coordinates differ from fibre noise only by a deterministic shift).

For a fixed coarse configuration, w_x=(I−Q)u_x is centered in the Gaussian fibre and has the same z-gradient as u_x. Every possible gradient component lies in the one-site exterior collar of the enlarged fine cube: shared plaquette tails differ by at most one in each coordinate. For a torus with n'+2≤N, the number of translated such collars containing a fixed link tail is at most
```
B_n' = (n'+2)^4 - n'^4.
```
This counts only collar memberships, not all far exteriors. Let W=Σ_x w_x. The Gaussian Poincaré inequality given V (covariance β⁻¹K⁻¹≤20/β), pointwise Cauchy–Schwarz on each coordinate and the score estimate give
```
||W||² ≤ (20/β) E ||Σ_x ∇w_x||²
       ≤ (20/β) B_n' Σ_x E ||∇u_x||²
       ≤ B_score S0,
B_score = 11520 B_n' A_n m_r².
```
No bound on normalized orientations of arbitrarily small residuals or total-torus number of overlapping exteriors is required.

This direct collective bound is exactly the quantity needed in the proof of §1. Using ε≤min(1,24 A_n m_r²) from the Gaussian conditional information estimate, C_F≤480 from Gaussian fibre coercivity, and fixed α∈(0,1), Young's inequality gives
```
E'_n'(f) ≥ (1−α) Φ(f)
  + [1 − ε − C_F B_score/(α n'^4)] (2n/n')^4 E_c_n(Ff).
```
Thus with r≈sqrt(n) for exponentially growing n, both the losses in the bracket and the geometric buffer fractions are summable, after sufficiently large n for positivity. In the stated additive conditional model it gives a full buffered split mechanism, without a separately assumed (D_buf) inequality. The model is explicitly gauge-fixed: fine exterior observations are the canonical fine links, coarse perturbations are relative gauge coordinates with zero exterior values, and H_x fixes all coarse values and the far free coordinates. Since the reference lift at far links depends only on fixed outer coarse values, these identifications hold within this model. A global Gaussian gauge choice that makes exterior observations depend on inner gauge variables is not covered by this result.

This is still **not** the physical free-field mass gap: the uniform positive coarse-start hypothesis in the required physical limit is separate and generally fails for an unconfined massless Gaussian field. It is not a proof for the interacting Wilson law or the iterated pushed-forward measures.

### What carries over directly to a fresh Wilson input

There is an exact finite-volume *support* fact that holds before linearization. Fix F_x and the coarse products G_x outside the inner coarse cube. The length-two coarse paths are edge-disjoint. For each fixed product path already fully outside, the constraint is redundant; for each such path fully inside, use its Haar fibre parametrization; for a straddling fixed path the one unknown link is determined by the product and the other (exterior) link. Unfixed inner coarse paths lie entirely within the enlarged fine cube. All unused edges have product Haar reference. Disintegration of the product Haar reference along these disjoint paths, followed by the Wilson density reweighting, shows the conditional law of fine interior variables depends on the exterior fine links only through (i) the exterior links of plaquettes meeting the interior and (ii) the exterior segment of a straddling fixed coarse path. Both lie in a one-site collar. The conditional prediction of a coarse function centered against G_x therefore has that locality for a fresh Wilson specification. This fact alone supplies no decay of its sensitivity to the collar.

An interacting analogue of the above derivative method would suffice: a uniform averaged fibre gradient Poincaré bound and a small averaged boundary-score norm controlling the gradients of the conditional predictions. For a collar link, differentiating the local conditional Wilson density gives a conditional covariance with its local action score (including differentiation of any explicitly substituted inside link for a straddling fixed path). The coarse outside values are held fixed and the unfixed inner coarse paths are within the buffer. This is the genuine interaction derivative to control; unconditional plaquette moments do not on their own bound the response for every L² observable, especially on rare large-field configurations. After a canonical gauge choice the collar support may expand by a fixed amount due to the short tree paths, preserving its surface-order overlap. Actual recursively pushed-forward laws need not be local Wilson specifications; even this support statement then needs a quasi-local replacement.

### Remaining issues

The Gaussian score calculation avoids the separate normalized discarded-response assumption, but neither its uniform sensitivity bound nor the needed fibre Poincaré estimate has been established for the actual interacting law. Coarse-start and physical reconstruction remain separate.

The score computation has an independent small numerical control (`python research/check-shell-score.py`). For N=8, 11,520 free fibre indices with a width-four inner update (720 near, 10,800 far), the direct Schur score and the shell expression agree to 6.4×10⁻¹⁴ absolute tolerance, and all 7,875 structurally noncollar far rows are exactly zero by sparse support. The translated collar count for width four is 1,040. This is not a numerical test of the interacting law or the all-functions inequality; it independently checks the finite matrix support and Schur identity. Lean checks local plaquette tail locality and the collar count at named sizes in addition to the previous finite geometry.


## 6. Audit correction: exact canonical-to-physical energy interface

The unaugmented physical exterior need not be identical to the canonical
exterior. This matters because fixing only physical exterior links and
fixing canonical links are different operations. The sufficient energy
bound in §1 does not need that identity.

Write `T` for the full collection of transporters along the anchored
trees, with `T=1` at anchors; `V` for the coarse straight-path products;
and `z` for the 45 canonical free links in each two-cell. The
coordinate map is invertible: in canonical variables put identity on
tree edges, the corresponding V on each of the four straight-path
crossing pivots, and z on every free edge; apply

```
U_e = T_tail(e)^(-1) U'_e T_head(e).
```

This recovers the original links, including edges across periodic seams.
For any gauge-invariant law, the gauges equal to identity at anchors act
by independent right translations on T, leaving V,z unchanged. To see
the factorization, integrate an arbitrary bounded test of T,V,z against
independent Haar gauges at nonanchors; by invariance of the law and Haar
translation, the result is the integral against product Haar T times
the marginal law of V,z. No density or conditional independence of the
interacting free coordinates is required. Invariant f depends only on
(V,z), so T is irrelevant to conditional predictions expressed in those
coordinates.

Let Z_out denote the free canonical links whose tails lie outside the
enlarged cube. Every fine tail in a complete two-cell of an inner
coarse origin is inside the enlarged cube: in shifted coordinates each
component is 2i+p+w+r with 0≤i<n, p,w∈{0,1}, 1≤r, which belongs to
[0,2n+2r) and has margin at least r−1. The two general arithmetic
lemmas in FibreGeometry.lean check this without fixing n or r. Apply
periodic reduction to this lifted interval.

Any exterior canonical crossing pivot therefore uses a coarse product
in G_x. With T given, even exterior physical links crossing the cube
boundary can be recovered from G_x,Z_out. Conversely T and F_x recover
every canonical free exterior value. Consequently the correct augmented
fields are exactly

```
J*_x = F_x ∨ G_x ∨ σ(T) = σ(G_x,Z_out,T),
H*_x = F_x ∨ σ(V) ∨ σ(T) = σ(V,Z_out,T),
u*_x = E[g_x | J*_x],   w*_x = (I−Q)u*_x.
```

Use A=σ(T) in §1 from the start. Conditional variance against J* is no
larger than against the original F_x. The fibre and collective response
estimates may now be proved entirely in (V,z), with T dropping out.
This is an exact sufficient test for the original physical cube energy,
not an equality of the original and augmented cube energies. In
particular, a collective norm bound for the starred responses is not
a bound for the sum of the original unaugmented responses. We use
starred predictions throughout this application. The Gaussian results
in §§3 and 5 apply to the corresponding canonical test in their
explicit proper relative additive model; they do not establish any
interacting conditional estimate.

For a fresh Wilson input, product Haar on the original U becomes
product Haar in (T,V,z): order tree transporters by depth and use
Haar-preserving translations along their incoming links, then translate
the other links by fixed T; the pivot is V itself. The Wilson action is
just the same sum of elementary plaquette deficits in the canonical
links, independent of T. Thus, given G_x and Z_out, the remaining
variables (V_inner,z_near) have a local density, obtained by retaining
only plaquettes containing a variable-dependent canonical link. Any
far free coordinate in such a plaquette lies in the one-site collar
since all inner coarse pivots are inside the enlarged cube. Hence
u*_x has exact collar support for this fresh specification. For
differentiable bounded tests, differentiation in a unit tangent
direction of a collar link yields the conditional covariance of g_x
with the local log-density score −β ∂S; g_x has no explicit dependence
on the free variable. The normalization subtracts the mean of this
score. This support and score identity are exact, but they give no
decay across the buffer by themselves. Recursively blocked densities
may be nonlocal.

### Rare-sector acceptance control

The starred fibre form and Var(f|V) both disintegrate over V.
For any gauge-invariant measurable coarse event E with positive
probability, localization by 1_E commutes with Q and H*. If f is a
test, its localized squared terms are the original fibre integrands
restricted to E. Thus an all-L² inequality implies an essentially
uniform conditional inequality over the admissible coarse sectors
(with due regard to the invariant test class); the small probability
of E alone cannot control a test normalized on E. An average of
per-sector Poincaré constants is insufficient. One must prove the
operator inequality, control localization by another energy, or justify
a smaller test class. This is not a counterexample for Wilson.

To independently exercise the interface, run
`python research/check-canonical-bridge.py`. It reconstructs exact
noncommuting signed-coordinate quaternions in both directions on
periodic tori, including all sixteen phases and mixed seam origins;
it also verifies that nonanchor gauge translations preserve (V,z)
while changing the physical exterior. A finite two-bit negative
control exhibits normalized variance one and zero single-coordinate
heat-bath form on a rare sector, even as its probability tends to zero.
The audit run at N=6,8,10 exercised 112 phase/size configurations and 2,427,904 exact exterior-link reconstructions; the rare-sector control passed at probabilities 1/2, 1/100 and 1/1,000,000. Neither test samples Wilson or certifies analytic conditional mixing.
