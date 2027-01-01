# From rough-sector energy to a certifiable normalized cube Rayleigh test

Status: analytic and exact finite-certificate interface for the **actual fixed-V** unrestricted fresh SU(2) canonical fibre. The frustrated-sector energy, descent and numerical trials are not spectral witnesses. Two complementary reductions below identify exactly what a certificate must compute. Neither proves existence of a bad spectral sector or the full F bound.

Write Ω=SU(2)^L for the L=45(N/2)^4 free coordinates, product Haar baseline ν; S(z) is the actual Wilson action S(V,z), and μβ∝exp(−βS)ν. For cube C use μβ-conditional expectation given z_out(C), and Φ_m=m^(−4)Σ_C E Var(f|outside C). Fixed tree and pivot coordinates do not change. λβ(V,N,m)=inf_{Var>0} Φ_m/Var is the gap of this normalized form (not the physical Hamiltonian gap).

## 1. The real endpoint height for a heat-bath cube

Let A,B be disjoint nonempty open sets of Ω whose complement is Haar-null, so the test 1_A has variance μβ(A)μβ(B). A sign of a continuous observable with null level set is one example. All infima below can be taken over the named open sets, no boundary mass assumed. Write e_A=inf_A S, e_B=inf_B S and e_0=min S=min(e_A,e_B). For a cube C write z=(h,u) where h is its exact fixed exterior, u its updated variables; set e_C(h)=min_u S(h,u). Define the joint endpoint height
```
Γ_C(A,B) = inf_{(h,u)∈A,(h,v)∈B}
             [S(h,u)+S(h,v)−e_C(h)] ,
Γ=min_C Γ_C .
```
Use +∞ when the pair set is empty. The same h in both endpoints is essential. This is not the continuous-path maximum of the action: the actual heat bath can jump between configurations differing arbitrarily inside one allowed cube with no intermediate path. The conditional minimum subtracts the low-temperature contribution of the conditional normalizer. This is the Wilson specialization of the general transition-cost principle in [Cirillo et al., Metastability for General Dynamics with Rare Transitions](https://link.springer.com/article/10.1007/s10955-015-1334-6), §2.2.

Set Z(h)=∫exp(−βS(h,u))du over the actual free variables of C, and Z_A(h),Z_B(h) its restrictions to the two slices. Joint equilibrium endpoint sampling in the block has exact density exp(−β[S(h,u)+S(h,v)])/(Z_total Z(h)). Therefore
```
E Var(1_A | outside C) = (1/Z_total) ∫ dh Z_A(h)Z_B(h)/Z(h).
```
This identity uses actual normalized heat baths and genuine Haar on the free coordinates; no discrete center reduction.

For fixed finite N,m,V the minimum e_C(h) is continuous by compactness and uniform continuity of S. For any ε>0, uniformly in h, integrate over a product chordal ball around a conditional minimizer: S≤e_C(h)+ε there. A link occurs in six plaquettes and normalized trace is 1-Lipschitz under quaternion multiplication, so a ball of radius ρ_C=min(1/10, ε/(6 max(1,L_C))) in each of L_C updated variables suffices. Its Haar mass is at least v_C=(ρ_C³/100)^L_C, and
```
v_C exp(−β[e_C(h)+ε]) ≤ Z(h) ≤ exp(−β e_C(h)).
```
For the upper bound on the endpoint integral, use the lower normalizer and H_C≥Γ_C on the pair set. For its lower bound, choose a pair in the open pair set within ε of the infimum. The pair set is open in (h,u,v); continuity of S and e_C yields a positive product-Haar neighborhood on which H_C≤Γ_C+2ε. The upper bound on Z(h) then gives the lower integral. No uniformity in N is asserted for these neighborhoods. Taking β→∞ and then ε→0 proves the Laplace exponent for each nonzero pair integral. The same open-set argument gives the exponents of Z_A,Z_B and Z_total. Since the number of cubes is fixed and finite, their sum has the minimum exponent. Hence
```
lim_{β→∞} −β⁻¹ log [Φ_m(1_A)/Var_(μβ)(1_A)]
 = Γ − e_A − e_B + e_0 = Γ−max(e_A,e_B).             (RATE)
```
This is an exact fixed-size result on the continuous conditional Wilson law, not a generic all-temperature estimate. The subtraction of the **larger** basin infimum matters: a rare basin can have a slow escape without the two wells having equal stationary mass. A local saddle or Hessian sign does not determine Γ.

For actual scale sequences a fixed-volume limit is insufficient. A finite bound follows by taking positive Haar neighborhoods in A and B where S≤e_A+ε and S≤e_B+ε, of masses v_A,v_B (an explicit ball must be proved inside each). Put v_* = min_C v_C. Directly from the previous inequalities:
```
Φ_m(1_A)/Var(1_A)
 ≤ (N/m)^4 (v_A v_B v_*)⁻¹
        exp(−β[Γ−max(e_A,e_B)−3ε]).                 (FINITE)
```
The factor is N⁴/m⁴, with the target's normalization. The entropy and barrier must be controlled along the actual admissible sequence of N,m,β. In particular no finite-volume Arrhenius exponent, even positive, alone refutes uniform F.

A complementary sufficient condition does not charge the entire volume through v_A,v_B. If for every exterior h admitting both A and B slices, inf_{v∈B_h} S(h,v)≥inf_{u∈A_h} S(h,u)+Δ for every relevant cube, the same conditional cap normalizer (take an unrestricted conditional minimizer) gives Pr(B|h)≤v_C⁻¹ exp(−β[Δ−ε]). Exteriors with empty B slice give zero exit. Averaging over x∈A and dividing by its variance gives
```
R(1_A) ≤ (N/m)^4 v_*⁻¹ exp(−β[Δ−ε]) / μβ(B).
```
A rare basin with μβ(B)≥1/2 is therefore allowed; this is a stringent **uniform conditional escape cost** that must be certified, not inferred from a trial's energy. For finite N the sharp (RATE) is often easier to use. The known central and Abelian saddle descent witnesses argue against treating those fields as stable basins, and any larger-period candidate still needs explicit common-exterior endpoint estimates.

## 2. A two-sided whole-L² comparison to a finite label problem

The following gives a certificate route without falsely discretizing sample paths. Partition each single-link Haar space into finitely many measurable positive-mass bins K_l, with representative r_l and chordal covering error ≤η: d(z,r_label(z))≤η almost everywhere. Let label vector ℓ, weights w_l=Haar(K_l), rounded potential S_r(ℓ)=S(V,r_ℓ), and actual piecewise constant comparison density ν̃∝exp(−βS_r(ℓ)) against the original product Haar. Its label marginal is exactly the finite positive distribution
```
π(ℓ) ∝ exp(−β S_r(ℓ)) ∏_e w_(ℓ_e).
```
Within a fixed label, the coordinates are independent restricted Haar variables. Do **not** interpret the representative as the actual conditional law: ν̃ is a continuous piecewise-weighted comparison law.

Let Q be conditional expectation onto the full label vector under ν̃, and P_C its true coordinate heat-bath projection. Given outside coordinate values, the conditional law of inside labels depends only on outside labels. Conditional on those labels, internal coordinates in every bin are independent. Thus P_C Q=Q P_C, verified by integrating the independent coordinates before or after resampling the inside labels. On Q's image P_C is precisely the finite label heat bath with weight π and original coordinate mask C; the normalized form is the exact finite label form Φ^lab_m.

For k=f−Qf, conditional on full labels the independent within-bin variables admit their orthogonal product variance decomposition indexed by nonempty coordinate subsets S. Conditional variance after revealing the within-bin coordinates outside C equals the sum of the components whose supports intersect C. Since any nonempty S contains a coordinate whose tail lies in exactly m⁴ translated cubes,
```
m^(−4) Σ_C E_(ν̃) Var(k | full labels, outside coordinates C)
 ≥ ||k||²_(ν̃).
```
Conditioning on labels in addition to outside can only decrease variance, so Φ_(ν̃)(k)≥||k||². Commutation eliminates the cross energy with Qf. Variance splits as Var(Qf)+||k||². As long as at least one coordinate has two positive bins, the finite label gap λ_lab≤1: choose any nonconstant one-label test; only its m⁴ containing cubes contribute, each energy ≤ its variance. Thus the entire normalized ν̃ gap is exactly λ_lab, not just a lower bound on label-measurable tests:
```
λ(ν̃)=λ_lab.                                            (LABEL)
```
This is a conditional-product specialization of known spectral decomposition methods (e.g. [Madras and Randall](https://randall.math.gatech.edu/r-factor.pdf)); the exact normalized equality uses the independent within-bin Haar variables and coordinate coverage, rather than general restriction/projection-product estimates.

For the actual μβ, pointwise Lipschitz gives |S(z)−S_r(ℓ)|≤6Lη. Its density ratio to ν̃ therefore has max/min at most exp(12βLη) (normalizing constants cancel from that quotient). As in the sector-perturbation comparison, both the variance and each conditional energy are infima of E[(f−g)^2] over the same fixed measurable classes. Upper and lower density ratios compare these infima directly before taking the Rayleigh infimum. Hence
```
exp(−12βLη) λ_lab ≤ λβ(V,N,m) ≤ exp(12βLη) λ_lab.     (CERT)
```
This is a true two-sided finite-parameter approximation theorem for the **whole actual continuous** gap with a controllable factor. The discretization must become finer with volume and coupling; it is not a uniform gap theorem. If finite label weights are made rational with unnormalized relative error in [exp(−ζ),exp(ζ)], an additional factor exp(2ζ) is sufficient by exactly the same variance-minimum comparison. For a gauge-invariant-only target, a label upper witness must be checked invariant (or transferred by a separate valid invariant test); the unrestricted canonical lower bound is sufficient.

## 3. Making the cells and finite spectral certificates exact

Use the SU(2)=S³ Haar Hopf chart q=(√u cos φ,√u sin φ,√(1−u)cos ψ,√(1−u)sin ψ). U(0,1) u and uniform phases are independent (e.g. normalize two independent complex Gaussians; their squared amplitudes are independent mean-one exponentials, and the ratio is uniform). Divide each of u,φ/(2π),ψ/(2π) into K equal intervals; endpoints and degenerate amplitudes are null. There are K³ bins of **exact equal Haar mass** 1/K³. Relative to each midpoint, chord error ≤√(2/K)+π/K: squared radial error ≤2/K by |√a−√b|≤√|a−b| and changing the phases contributes at most π/K in norm. For K≥16, use the coarser bound 4/√K. Choose a rational unit-quaternion representative within a certified additional distance η0 of each midpoint, e.g. stereographic rational approximation in a chart away from its missing pole. Then η≤4/√K+η0; bounded perturbation makes both representative and energy interval errors explicit. This is a principled way to reduce to finite labels without an unknown Haar-bin mass. State count is (K³)^L, far too large for brute force in the desired regime; a usable certificate must exploit locality, symmetry, coarse-sector structure or rigorous bounds on the finite problem.

For rational label weights normalize π rationally. Let D, W be the actual symmetric label cube-energy and variance matrices:
```
D = m^(−4) Σ_C [diag(π) − B_C],
(B_C)_(x,y) = π_x π_y / π_out(x_out) if x_out=y_out, else 0,
W = diag(π) − π πᵀ .
```
To certify a discrete lower bound λ_lab≥c, give an exact rational positive-semidefinite certificate for D−cW on the quotient by constants (fix one coordinate of a test vector to zero). For an upper bound, give any explicit nonconstant rational test vector f and compute fᵀDf/fᵀWf exactly; no need for the exact finite eigenvalue. Multiply by the corresponding factor in (CERT). A concrete actual spectral obstruction is then a sequence of such upper certificates tending to zero with admissible parameters and controlled approximation error, extended to a positive-mass neighborhood of V by the existing perturbation bound. A lower certificate on a single finite problem is not uniform F.

## 4. A concrete gauge-invariant staggered Rayleigh candidate on V*

The explicit period-expanded rational trial in frustrated-center-sector is useful for choosing an order parameter, not for estimating its equilibrium variance. On the fixed V* of that note define, using the **first fine 12 plaquette** based at each even anchor 2y,
```
F_stag(z) = Σ_(coarse y) (-1)^(y_1+y_2) Re P_12(2y).
```
This is gauge invariant. Moreover, every positive link in the chosen even-anchor fine face has even parity in its own direction. None is a straight coarse pivot, so its canonical value is either a fixed identity tree link or a free coordinate independent of V. Thus the very same function of z remains gauge invariant on neighboring coarse sectors; the previous fixed-test density-ratio comparison applies without changing or averaging the observable. Translation of the raw field by two fine sites in direction 2 preserves V* exactly and changes F_stag to −F_stag (coarse side N/2 is even). It preserves the canonical law, as the translation preserves the anchored tree/gauge geometry, product Haar and Wilson action. Translation by two in direction 1 also works followed by the anchor center gauge (-1)^(y_2), extended constantly on each coarse cell: it restores the flipped V_2 while keeping all other products, and gauge-invariant plaquettes unchanged. Thus E_(μ_V*) F_stag=0 exactly for every β,N in the sector. No symmetry breaking or ground-state characterization has yet been assumed.

On the rational period-expanded trial at t=1/16 in the previous note, an exact sum over the four even anchors of its 4×4×2×2 supercell yields
```
Σ_(a,b∈{0,1}) (-1)^(a+b) Re P_12(2a,2b,0,0) > 12/25.
```
Hence F_stag/N⁴ >3/400 on that trial, and the opposite sign on its translates. This is a verified distinguishing property of real admissible configurations, not an assertion that those trials are typical. It gives a specific test rather than an unspecified orientation.

For each translated fine cube C of side m form the exterior predictor by summing all terms of F_stag whose free-link tails do not meet C, plus the mean of the omitted sum if desired. Every possible omitted anchor lies in the one-tail enlargement of C, and there are at most (m+2)^4 such terms; each individual normalized trace has absolute value at most 1. Using the conditional projection as the L² minimizer compared with this explicit exterior function gives
```
Φ_m(F_stag) ≤ (N/m)^4 (m+2)^8.
```
No exact block sampling or dynamical assumption is needed for this upper bound. It follows that
```
if μ_(V*){|F_stag| ≥ c N⁴} ≥ a > 0,
then R(F_stag) ≤ (1+2/m)^8 (m/N)^4 /(a c²).
```
Therefore a genuine long-range staggered structure-factor lower bound on a sequence with m/N→0 would directly refute uniform F with an invariant observable. Equivalently a uniform F bound C_F puts an upper bound C_F (N/m)^4(m+2)^8 on Var(F_stag). If equilibrium staggered order is absent, this particular test need not be slow. The central energy obstruction and trial amplitudes do **not** imply the needed Gibbs mass or variance lower estimate: a tiny neighborhood of a trial can carry exponentially small mass. The actual remaining theorem for this test is the structure-factor lower bound or a valid alternative test, not checking more saddle eigenvalues. The same positive-mass sector comparison as earlier applies to a certified quotient once obtained.

## 5. Immediate consequence for the live rough-sector work

Neither the center-energy gap nor a period-two Hessian calculation is a spectral certificate. To continue the explicit frustrated sector, test the specific invariant staggered observable above under the actual law, evaluate its **actual** cube endpoint flow or build a controlled label upper Rayleigh certificate with (CERT). A proof of positive barrier must exclude *all* cube jumps across the proposed basin, not merely continuous interpolation paths in an ansatz. An actual small quotient can falsify the sector-uniform target; failure to find one does not prove a lower bound. The two-sided approximation lets a verified finite spectrum genuinely bound the continuous one (with stated error), unlike a center-only lattice calculation. This section is a route to a concrete certificate, not its completion.
