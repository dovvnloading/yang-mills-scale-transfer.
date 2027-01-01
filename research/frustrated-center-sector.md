# Explicit frustrated coarse sectors force noncentral fine fields

Status: actual fixed-sector energy obstruction and conditional concentration bound (handwritten), not yet a spectral bottleneck. This strengthens the coarse-cap stop test by naming a concrete rough coarse sector and establishing what the conditional fine law does there. In particular a fixed center-valued reference cannot serve as a uniform small-field repair target.

## 1. The sector and an admissible continuous trial field

Take fine side N a positive multiple of eight, coordinates modulo N, and the canonical straight-path fibre of buffered-transfer §6. Use direction labels 1,2,3,4 and normalized S(U)=Σ_p(1−Re P_p). On coarse vertices indexed by y=x/2, freeze
```
V_2(y)=(-1)^(y_1),        V_1(y)=V_3(y)=V_4(y)=1.
```
This is a valid periodic center-valued coarse configuration V*. Every coarse 12 plaquette is −1; every other plane is +1. The reference lift and all fixed canonical tree and pivot links are central. The actual free coordinates are unrestricted SU(2) variables under the conditional Wilson density.

Let q be a unit quaternion with real part 1/√2 and angle π/4, q⁸=1. On raw fine links take U_2(x)=q^(x_1), and U_1=U_3=U_4=1. N divisible by eight ensures that even the seam plaquettes in the 12 plane equal q. Length-two coarse products at x even are U_2(x)U_2(x+e_2)=q^(2x_1)=(-1)^(x_1/2), exactly V*. The other coarse products are identity. Gauge-transform along the canonical trees; coarse products at the anchors and S are preserved. Denote this admissible trial in the canonical fibre by z*:
```
S(z*)=(1−1/√2) N⁴ < (3/10)N⁴.                 (TRIAL)
```
Constant Abelian curvature backgrounds are established objects (Bhattacharjee et al. v7, [Theorem 476 and Lemma 479](https://hexagonmath.org/pdf/2610.00341v7#page=260)); the use below is an explicit comparison with every central lift of these fixed straight products, not a new classical flux construction.

## 2. Lower bound for every center-valued lift, including arbitrary transverse defects

For a central fine field with the exact coarse products V*, encode a negative fine plaquette by 1 and a positive one by 0. It costs two units of S for each negative face. Index the disjoint 2×2 12-face tiles by an even-even anchor a=(x_1,x_2) in the first two coordinates, at every transverse pair y=(x_3,x_4), including odd transverse indices. Define B_a(y) in {0,1} to be the parity of the four negative 12 faces of that tile. For y even-even, B_a(y)=1 by the coarse constraint and exact perimeter cancellation. Plaquettes inside the disjoint tiles give
```
n_12 ≥ Σ_(a,y) B_a(y).
```
For a positive transverse edge y→y+e_d, d=3,4, the two tile parities differ only if there is an odd number of negative mixed-plane side plaquettes in the 2×2×1 prism between them (multiply all center plaquettes on its boundary; each fine edge cancels twice). Any such differing edge therefore costs at least one negative mixed face. When summing this bound over all tile anchors of the plane and all transverse edges, each mixed 1d or 2d face belongs to at most **two** of these prism walls: the tiles immediately adjoining its edge in the respective 12 plane. It cannot occur in another transverse direction or transverse edge index. Thus
```
n_mixed ≥ (1/2) Σ_(a,y→y+e_d) |B_a(y)−B_a(y+e_d)|.
```
This counts periodic seams as well, and does not assume a uniform sign field or ignore the possibility of defects escaping into other planes.

Now fix a. The transverse lattice has M=N²/4 even-even sites, all pinned to B=1, and 2M mixed-parity sites. Each mixed-parity site y has **two distinct even-even neighbors** along the coordinate where it is odd. Count their two incident edges once each; their cut contribution, with coefficient 1/2, is 1−B_a(y). Adding the site's own contribution B_a(y) gives one, regardless of its actual label. The pinned sites contribute M, the mixed sites 2M, and all remaining site/edge contributions are nonnegative. Hence the site and edge sum is at least 3M per a. The number of a is N²/4. We obtain for every central fine field in the actual fixed coarse fibre
```
S(Z) ≥ 2(n_12+n_mixed) ≥ 6(N²/4)^2 = (3/8) N⁴.     (CENTER)
```
The terms involving the 34 plane were not needed. In particular the central restriction has a strictly positive **extensive** energy disadvantage compared with (TRIAL); the gap per N⁴ is at least δ=1/16, a conservative rational constant since 1/√2−5/8>1/16.

## 3. Conditional law: noncentral fine fields are not an exceptional tail in this sector

In the canonical fibre round each free link to a closest element in {+1,−1}; call the rounded field Z. This is a deterministic map (ties immaterial). All tree and pivot coordinates are already central, so Z remains in the exact same coarse sector. For a free link e let d_e be its distance to the nearest center element. Telescoping each fine plaquette product and using normalized trace Lipschitz in chordal distance gives the global energy estimate
```
|S(z)−S(Z)| ≤ 6 Σ_(e free) d_e
```
since a positive link is incident to six plaquettes. Unlike changing the coarse sector, the rounding is a comparison inside the canonical fibre. Nearest-center projection is established (e.g. [Del Debbio et al.](https://arxiv.org/abs/hep-lat/9610005)); this calculation uses the exact anchored fibre, not the maximal-center-gauge effective model.

Put ε=δ/96. Use the product-Haar ball of chordal radius ε around each free link of z*. Its mass is at least (ε³/100)^{4N⁴}: the actual free count is 45(N/2)^4≤4N⁴ and Haar in the group has the cap lower bound from coarse-cap-obstruction §2 (with room to spare). For every field in the ball, S≤S(z*)+24ε N⁴=S(z*)+(δ/4)N⁴. Thus the actual conditional normalizer at V* is at least
```
exp(−β[S(z*)+δ N⁴/4]) (ε³/100)^(4N⁴).
```
This shows, uniformly in N divisible by eight,
```
μ_(V*){S≥ S(z*)+δN⁴/2}
 ≤ exp[ N⁴(−βδ/4+4 log(100/ε³)) ].
```
In particular it is ≤exp(−βδ N⁴/8) for β≥(32/δ) log(100/ε³). This is a quantitative low-energy bound for the actual interacting conditional law, with no assumption about stationary local minima.

On the complementary event, (CENTER), (TRIAL) and rounding give ∑ d_e≥δ N⁴/12. At most 4N⁴ free links with d_e≤ε contribute at most δ N⁴/24 to this sum, whereas each other d_e≤√2<2. If H counts free links with d_e>ε, necessarily H≥δ N⁴/48. We have obtained
```
μ_(V*){H≥δ N⁴/48} ≥ 1−exp(−βδ N⁴/8).              (NONCENTRAL)
```
This event is about distances to *either* center value, hence is stronger than simply recording large distance from the particular reference pattern. The distribution in the actual fibre is overwhelmingly away from every global center-valued small-field chart. Rare bad coarse sectors can therefore contain highly non-rare fine defects, not merely isolated dirty fine initial states that become calm under enough fine-only resampling. A stationary fine heat bath cannot have a uniform high-probability center-clean destination on this sector.

At neighboring V′ use the common free coordinate space and density-ratio oscillation bound of sweep-closure-interface: if 12βΣ_pivot d(V′,V*)<log 2 then the conditional law of the same coordinate event H has probability at least half its probability under μ_(V*). The coarse marginal gives positive mass to this ball. This avoids relying on an exactly central, measure-zero sector, without asserting the event is typical under the full coarse law.

### Nondegenerate orientation observables for the next spectral calculation

At V* the true canonical free-link law is invariant under common conjugation, since tree and pivot values are central. Write v_e for the imaginary three-vector of the unit quaternion at free link e. Each component has mean zero, and its second moment is one third E|v_e|² by rotation symmetry. Since |v_e|²=(1−|Re U_e|)(1+|Re U_e|)≥d_e²/2, (NONCENTRAL) gives
```
Σ_(e free) Var((v_e)_1) ≥ (ε²δ/288) N⁴ [1−exp(−βδN⁴/8)].
```
This supplies nondegenerate actual observables for the stronger unrestricted canonical fibre test, not a collective mode: the trace bound does not imply that a sum of components is coherent, or that any conditional variance is small. The components are not residual-gauge-invariant, so cannot themselves refute a gauge-invariant-only target. For that target use relative orientation inner products or other invariant functions and establish their actual variances and conditional energies.

## 4. Neither obvious candidate is a metastable minimum: exact constrained descent witnesses

A spectral search should not be built around a stationary field known to be unstable. Both the central reference and the simple flux trial admit negative curvature **within the exact fixed-V* fibre**, even with sufficiently large cube-local perturbations.

For the central reference, the canonical trial differs by a commuting phase −π/4 on direction-1 links with odd second parity and +π/2 on direction-2 links with both first and second parity odd. These are all free coordinates (neither a tree edge nor a straight pivot). Interpolate those two phases by a parameter t from 0 to 1, keeping fixed coordinates untouched. Three quarters of 12 plaquettes have holonomy angle πt/4 and the remaining quarter, π−3πt/4; all other plaquettes stay at identity. Thus the action density is
```
s(t)=(3/4)(1−cos(πt/4))+(1/4)(1+cos(3πt/4)).
s'(t)=(3π/16)(sin(πt/4)−sin(3πt/4))<0 for 0<t<1,
s''(0)=−3π²/32<0.
```
There is no barrier along this admissible path from reference to trial.

More importantly the constant-flux trial is itself a saddle under a genuinely noncommuting direction that respects every coarse product. Write p∈{0,1}⁴ for each fine tail parity and i,j,k for quaternion imaginary units, q=(1+k)/√2. In canonical gauge the trial edge exponents in q units are:
```
U'_1(x)=q^(−p_2);
U'_2(x)=1 if p_2=0, else q^(4 floor(x_1/2)+2p_1);
U'_3=U'_4=1.
```
Choose a parity-periodic right-tangent field A_e purely imaginary. Set it to zero if p_3=p_4=0 and on all links in directions 3,4. At other tails:
- direction 1: A_e=j if p_1=0,p_2=1, and A_e=i otherwise;
- direction 2: A_e=−j if p_1=0, and zero otherwise.

All affected links are free since there is nonzero transverse parity. The exact path U'_e(t)=U'_e exp(tA_e) leaves V* and tree links unchanged. The first variation vanishes: the raw constant-curvature field is stationary (opposite oriented incident plaquette factors q and q⁻¹ cancel and the other four are identity), preserved by the canonical gauge; additionally the witness is perpendicular to k so each first derivative has zero real part. Using quaternion multiplication in Q(√2), evaluate the second derivative on one 2⁴ parity cell of 96 positive plaquettes:
```
S''_cell(0)=24−18√2 < −1.
```
For positive factors U'_e, the first and second jets are U'_e A_e and −|A_e|²U'_e; inverse factors have jets −A_e (U'_e)⁻¹ and −|A_e|²(U'_e)⁻¹. Apply the ordinary second-order product rule to each four-factor word and take negative real part. The computation below verifies the displayed exact algebraic number, not an approximate Hessian eigenvalue. Translation by any even anchor changes some base factors by center signs whose product on each plaquette is 1; hence the per-cell result is identical across the entire periodic torus, also at the seam for N divisible by eight.

For either witness, restrict the directions to free-link tails in an aligned cube of side L=2M. For the trial witness the full-cell second derivative is <-1 and all |A_e|≤1. A plaquette cut by this restriction has absolute second derivative ≤(Σ |A_e|)²≤16 (unit product factors preserve quaternion norm). At least (M−2)⁴ whole 2-cells are strictly inside the cube, while other possibly affected plaquette base sites lie within a one-tail enlarged cube; an upper bound for the cut contribution is 96[(2M+1)^4−(2M−4)^4]. Therefore the total restricted second variation is negative for all sufficiently large M, provided the update cube fits in the torus. The center-path witness obeys the same argument with bounded tangent norm π/2 and a strictly negative interior per-cell derivative. These are actual local descending perturbations at the stationary points. They reject treating either field as an isolated stable well for a slow-mode test. They do **not** establish the nature or count of true minimizing configurations, nor show that a heat bath escapes every other possible well.

### Period-two relaxation is not safe either

As a diagnostic, restricted the **actual** canonical variables to one repeated parity cell (after dividing out the known central R signs). Every plaquette has at most one occurrence of each 45-coordinate orbit, so a coordinate update that aligns its unit quaternion with its signed staple sum is exact conditional energy minimization in this ansatz. Six seeded coordinate-descent restarts (seed 123; two near the reference/trial, four independent random unit initializations; up to 1,200 sweeps, stop when energy change <10^−11) converged numerically to action 4.13883396885 per parity cell, below the Abelian trial. This is an optimization diagnostic, not sampling and not a proof of global optimality.

The Bloch Hessian at the first numerical endpoint was evaluated on momenta with coarse-coordinate components in {0,π/2,π}, with each mixed-face Hessian block multiplied by its cell-offset phase. At zero momentum its three lowest eigenvalues were within 5·10^−7 of zero; at (π,π,0,0) two eigenvalues were approximately −0.443 and −0.440. This suggests an instability toward doubling the first two fine periods rather than treating the 2-cell relaxation as a genuine minimum of the larger problem. The numerical endpoint alone is not a certified stationary point.

To eliminate dependence on floating point for a concrete statement, the checker contains a fixed 45-row rational table of nearest stereographic coordinates with denominator 64 (relative to R), and a 45-row integer alternating direction table derived from the negative Bloch direction. Its perturbation multiplies each free link by the exact unit quaternion
```
((1−t²|A_e|²)/(1+t²|A_e|²), 2t A_e/(1+t²|A_e|²)),
A_e = (-1)^(floor(x_1/2)+floor(x_2/2)) a_(p,d).
```
Here a_(p,d) is the tabulated integer three-vector. The entire path holds tree and pivot coordinates fixed. In the 4×4×2×2 supercell exact rational quaternion multiplication of 384 plaquettes verifies that the t=0 action per parity cell is less than 21/5, and the t=±1/16 action is less than 81/20 with a decrease of **more than 1/10** per parity cell. Translation symmetry gives equal energies at the two signs. These rational configurations tile the full fixed sector for N divisible by eight. This is a certified lower-energy period-expanded trial, not a proof that every period-two configuration is unstable or that the exact numerical minimizer is unstable. In particular its action density is below 81/320, still farther below the central lower bound 3/8. The fixed-cell ansatz must not be treated as a global minimizer for conducting a low-temperature spectral test; larger periods or genuinely nonperiodic minimizing patterns remain to be analyzed.

## 5. Next spectral test, and what is not proved

We have located actual rough sectors in which center-small-field repairs cannot become stationary typical behavior. It would be wrong to conclude the spectral gap is small just because the low-energy configurations are noncentral. The constant-flux trial need not be a minimizer; neither its stability nor a coherent orientation across the actual conditional law has been established. In particular the common coarse stabilizer at V* includes global conjugation. Noncentral link orientations might fluctuate independently, or carry soft collective modes; the above bound does not distinguish those cases.

The next concrete spectral test is to identify the true low-energy manifold and the cost of interpolating between its distinguishable **gauge-invariant** sectors (or, separately, of the stronger unrestricted canonical L² condition), then exhibit a test f with certified normalized conditional cube Rayleigh quotient tending to zero, or prove a sector-uniform lower bound. Use the exact positive-mass perturbation comparison already established; do not mistake an empirical mode, Hessian eigenvalue at the trial, or a center/noncenter energy difference for that quotient. If such a counterexample is unavailable, the alternative is to develop local joint coarse/fine defect-energy accounting against the physical cube form. This note establishes a definite obstruction to universal center-clean conditioning, not a proof that F fails.
