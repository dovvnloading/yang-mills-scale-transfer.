# Replace the global small-field event by locally collared exceptional regions

**Status:** handwritten finite-volume analytic estimates for the fresh SU(2) Wilson fibre, building on the exact canonical geometry and PR #6. The integer arithmetic and independent finite controls are checked separately. Neither full defect absorption nor the physical mass gap is claimed.

## 1. A rigorous obstruction to using the global chart box

In [nonlinear-fibre.md](nonlinear-fibre.md) the defective inequality uses the conditional probability p(V) of a product chart box of free links, with half side a=1/65536, and pays the entire sector when p(V)<1/2. We now show that this latter case is unavoidable on sufficiently large tori, uniformly over V. The issue is not only that the preceding union upper bound was loose.

In canonical fixed-fibre coordinates, a free link belongs to six elementary plaquettes. Holding V and every other free link fixed, each plaquette term is the real part of a unit-quaternion product containing the free positive link exactly once (or its inverse). Grouping these terms, the link has a von Mises–Fisher law on the unit S³:
```
dμ(q)=Z⁻¹ exp(κ Re(q h⁻¹)) dHaar(q),   0≤κ≤6β.
```
Indeed the six unit staples sum as quaternions, κ=β times the magnitude of the sum, and h is its unit direction (arbitrary when the sum is zero). All fixed pivots and tree links are included in these staples. This is exactly the conditional law of a fresh Wilson input, not an assumption about recursively blocked measures.

The positive chart box lies within the angular cap about R_e(V) of radius ρ=4a=1/16384, because |u_e|≤sqrt(3)a and the angle is arcsin|u_e|≤2|u_e|. For any κ the cap of a given angular radius has largest mass if its centre is h. To see this directly, integrate the intersections of the cap with superlevel sets of the density e^(κ Re(q h⁻¹)) by the layer-cake formula: the superlevel sets are concentric caps at h, their intersection with any other cap has volume at most the smaller cap volume, and equality holds for concentric caps. The normalization is centre-independent.

With that most favourable centre, the chordal sphere radial density is (2/π)sin²θ times exp(−κ(1−cosθ)), normalized by a factor at most one. On ρ≤θ≤2ρ, sinθ≥θ/2 and 1−cosθ≤θ²/2. For 0<ρ≤1/4, the exterior cap probability is therefore bounded **below**, independently of the other link values and V, by
```
b_β = (ρ³/8) exp(−12βρ²).
```
This uses 2/π≥1/2, interval length ρ, and κ≤6β. The same bound holds if h is not aligned with the chart centre, by the maximization just proved. Each link can be outside its cap with positive conditional probability regardless of the rest of the configuration. No independence approximation is used.

Order the M=45(N/2)^4 free links. For each link, the condition that the preceding links lie in their boxes is measurable in the other links and V. Iteratively condition on the other links and use the one-link estimate:
```
p(V) ≤ (1−b_β)^M ≤ exp(−M b_β).
```
If V is itself outside the coarse good sector and the designated box is empty, the same bound is automatic. For fixed β the upper bound tends to zero with N, uniformly in V. Also for β→∞ and N increasing such that
```
liminf log(N)/β > 3ρ² = 3/268435456,
```
we have M b_β→∞ and eventually every sector has p(V)<1/2. This statement is about the chosen cutoff and regime; it makes no assumption that a particular continuum scaling trajectory exists or satisfies the condition. It shows that the *global chart-box defect strategy of §5 in PR #6* can become tautological even without any test localization. It is not a counterexample to unrestricted fibre coercivity or the buffered transfer theorem.

## 2. Energy cost of a locally dense exceptional region

The exact group-metric inequality of [buffered-transfer.md](buffered-transfer.md) has a better local use. Fix V and an arbitrary nonempty finite set A of free links (which need not be connected for this section). Condition on every free link outside A. Denote by P_A the distinct elementary plaquettes incident to links in A; denote by T_A the distinct elementary plaquettes used by the canonical adjacent-swap paths for links in A. Both cardinalities are ≤6|A|, because each link has six incident plaquettes and the path recipe uses at most six. Write `S_A=(1/2)Σ_(p∈P_A)|P_p(U)−1|²` for the part of the Wilson action depending on A. No term outside P_A appears in its normalized conditional law.

Let 0<r≤1 and let η=r/200. Define a **collar eligibility event H_A** on V and the other links, as follows:
- Every reference plaquette of R(V) in P_A∪T_A has distance from identity ≤η.
- Every free exterior link belonging to any such plaquette has distance from its corresponding R(V) link ≤η. Fixed tree and pivot links already equal R.

This event involves only a finite collar; it is measurable without the variables in A. It does not require anything about distant curvature. Define the dense exceptional event E_A that **all** links e∈A have |U_e−R_e(V)|≥r. We stress that this is a two-threshold statement: the collar is much cleaner than the dense core. We do not assume every excursion belongs to such a core.

The weighted overlap 20 from PR #5 and the exact telescoping inequality, summed only over e∈A, give on E_A
```
r² |A| ≤ 20 Σ_(p∈T_A) |P_p(U)−1|².
```
If p∈T_A is not incident to A, all its links are fixed; on H_A its distance from identity is ≤5η by the bi-invariant triangle inequality, comparing its four links with R and then its reference plaquette with identity. There are at most 6|A| such plaquettes. Consequently on H_A∩E_A
```
S_A(U) ≥ |A| [r²/40−3(5η)²].
```
For a comparison configuration take all links in A within chordal distance η of their references (a product ball, not a point of Haar measure zero). By H_A, all plaquettes in P_A then have chordal distance ≤5η, so throughout that comparison ball
```
S_A(U) ≤ 3 |A| (5η)².
```
Each chordal ball of radius η has Haar measure at least η³/24: the angular ball of radius η is included and its radial integral ≥ (1/2)∫₀^η (θ/2)²dθ. Comparing the two action levels in the exact conditional density and using product Haar on A gives
```
μ(E_A | V,z_(A^c)) ≤ [24η^(-3) exp{−β(r²/40−6(5η)²)}]^|A|
                   ≤ q^|A|                  on H_A,
q = min(1, 24η^(-3) exp(−βr²/50)).
```
The last scalar inequality is 1/40−6/1600≥1/50, certified after clearing denominators. If the exponential estimate exceeds one, taking min(1,...) preserves the bound by triviality. The result is volume-uniform, supports arbitrary comparison reference holonomy and arbitrary distant exterior data, and incurs a cost proportional to the number of high-deviation links, not the ambient volume. For r small the constants require very large β; this is a conservative bound on these named configurations, not an optimized large-field expansion. In particular the estimate does not cover regions with arbitrary intermediate-amplitude or unclean adjacent links, or with bad reference curvature.

## 3. From conditional rarity to an actual weighted energy penalty

The previous section's rarity becomes useful because it is conditional on the exact complementary coordinates. Write k=f−Qf as in the buffered split. Denote P_A^HB k=E[k|V,z_(A^c)] (distinguish it from the plaquette set P_A). On the exterior-measurable H_A, split k into its single-update residual and its conditional mean. Using (a+b)²≤2a²+2b², the conditional tail bound and conditional Jensen,
```
E[k² 1_(H_A∩E_A)]
 ≤ 2 E[1_H_A Var(k|V,z_(A^c))]
    + 2 q^|A| E[1_H_A k²].                         (1)
```
This holds for arbitrary L² k, including tests concentrated entirely in a rare event. The first term explicitly charges the update energy of such a test. A heat-bath update of A exits E_A with conditional probability at least 1−q^|A| on H_A. Nothing in (1) follows solely from an unconditional probability estimate.

A useful extension avoids any assumption that independently occurring exceptional regions are disjoint. In the graph of free links joined when they share a plaquette, each vertex has at most Δ=18 neighbours (six plaquettes with three other links apiece). For a specified seed link, the number of connected sets of m links containing it is at most Δ^(2m−2): select a deterministic ordered spanning tree of each such set and encode it by its depth-first traversal walk of length 2(m−1). Its visited vertex set recovers the set, so this is an injective encoding. In particular, for q≤1/648,
```
Σ_(connected A containing seed) q^|A| ≤ q/(1−324q) ≤ 2q.
```

For every fine tail x, choose a translated side-n' cube centred about x by a fixed offset convention (1≤n'≤N). Let G_x^loc be the union of all events H_A∩E_A with A connected, containing at least one free link with tail x, and whose updated links all lie inside that cube. There are at most four seed links at any x, and A's entire updated set is inside the cube. The conditional expectation of the A-event given the exterior canonical cube and V is at most q^|A|, by the tower property from the smaller A update. The collar may extend beyond the cube or be partly inside it; no assumption that the collar is measurable in the cube exterior is needed for this upper bound. By the union/connected-set count,
```
μ(G_x^loc | V,z_out(x)) ≤ 8q.
```
Applying the residual calculation as in (1) to the entire cube gives
```
E[k² 1_G_x^loc] ≤ 2 E Var(k|V,z_out(x)) + 16q E[k²].
```
Thus with the starred full canonical cube form Φ and D_loc=N^(−4)Σ_x 1_G_x^loc (the local eligible-defect density),
```
E[k² D_loc] ≤ 2 n'^4/N^4 · Φ + 16q ||k||².         (2)
```
Every term corresponds to a translated cube; this is an operator inequality for a localized multiplication penalty without an extensive factor in its rarity term. In particular for s>0,
```
E[k² 1_{D_loc≥s}] ≤ (2 n'^4/(s N^4)) Φ + (16q/s)||k||².
```
For s fixed and q sufficiently small this controls concentrated test mass on configurations with positive density of the precisely defined collared dense regions. It does **not** bound the indicator of *any* defect on the lattice without a density loss, and is not an absorption of the global penalty in (G) of PR #6. Replacing that global penalty with a suitable localized penalty is now a concrete algebraic and geometric target.

## 4. Negative control: why the clean collar cannot be omitted

There are actual fixed-fibre boundary data at which a free link is driven away from its reference rather than toward it. Our exact periodic N=4 fixture uses V identity and tree/pivot links identity, and gives the other links central signs ±1. A mod-two elimination chooses free exterior signs so every one of the target link's six incident plaquettes equals −1 when the target is +1; each equals +1 when the target is −1. The conditional action contributed by the six plaquettes is 12 and 0 respectively. The conditional density then has κ=6β and centre −1. At large β the probability of being away from a small cap around the reference +1 tends to one, not zero. Explicitly, the target is direction 0 at (0,0,1,1). Exterior negative signs are direction 0 at (0,0,0,1), (0,0,1,0), (0,N−1,1,1), and directions 1,2,3 at (0,0,1,1). All seven links are free. The finite Lean embedding at N=16 independently checks the free ownership and parity of each of the six affected plaquettes; the exact checker replays at N=4,6,8,16 after independently discovering the fixture at N=4. This is consistent with the lower tail of §1; it rules out a boundary-uniform *upper* bound on deviations based only on large β or good coarse plaquettes. It does not refute the possibility of block updates controlling those boundary sectors.

The next problem is to prove a localized variance decomposition, with penalties charged to collared bad regions and their intermediate shells rather than the event that all links simultaneously lie in a cap. To recover the required unrestricted cube inequality one must also handle sparse defects, regions with moderately dirty collars, coarse sectors of high curvature, overlapping components and arbitrarily concentrated tests. The estimates in §§2–3 may be used for the dense-core part of such a decomposition; no complete decomposition is asserted. This is in the spirit of separating large- and small-field regions in constructive renormalization, not an assertion that the needed conditional estimates already follow from those methods. As in the original scale-transfer work ([Bhattacharjee et al., v7](https://hexagonmath.org/pdf/2610.00341v7)), one must separately control the recursively pushed-forward measures and coarse-start condition; the present fresh-Wilson bounds do not do that.

## Verification

- LocalDefect.lean checks the exact constants, all six incident plaquettes for each local link type, the dirty-boundary sign fixture, and combinatorial arithmetic for the connected-set bound. It does not kernel-formalize the layer-cake, Gibbs disintegration, path-energy, conditional probability or operator arguments.
- `python -O research/check-local-defect.py` independently checks local geometry/energy on exact Q8 configurations including a nontrivial pure gauge coarse reference, finds the dirty-boundary six-staple witness by exact mod-two elimination, verifies rational weighted-defect controls on synthetic conditional laws, and uses separate elementary numerical quadrature to sanity-check the aligned one-link tail. The audit passed 15 exact local-region checks at N=4,6,8, four dirty-boundary sizes (omitting one exterior sign was rejected under Python optimization), three synthetic conditional weighting fixtures and eight numerical quadrature cases. No Wilson Monte Carlo or continuum simulation is involved.
