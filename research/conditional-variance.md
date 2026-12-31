# Nonperturbative lower control of conditional Wilson variance

**Status:** handwritten probability argument with a finite Lean geometry/arithmetic certificate and independent numerical diagnostic. The mean/variance identities and asymptotic convergence are not formalized in Lean. No claim of novelty, weak-coupling exterior leakage, or a mass gap.

## Statement and connection to the scale transfer

Continue the exact four-dimensional periodic Wilson setting and convention of [the exterior-leakage note](exterior-leakage.md): even fine side N ≥ 16, normalized fundamental trace X(U), density proportional to exp(β Σ_p X(U_p)), β ≥ 0. C denotes untouched coarse-path information; Q denotes conditioning on all coarse straight paths; F denotes the fine exterior. For W the aligned 2×2 Wilson loop, write g=W−Eβ[W|C].

There is a local, nonperturbative lower bound on the normalization of this witness:
```
Eβ[g²] ≥ 1 / [2²⁴ (1+6β)²]      (β ≥ 0),
liminf_(β→∞) inf_(even N≥16) β² Eβ[g²] ≥ 1/24.
```
The same bounds hold for each separate exterior detour trace H_jk from §5 of the previous note, centered against C or even against Q. They therefore keep the denominator in a conditional covariance test from collapsing faster than the natural β⁻² scale, including in configurations with small or cancelling staples. This is not an upper bound on those variances, a bound on their cross-covariance, or a lower bound on the leakage ratio.

## 1. Exact conditional distribution of a single fine link

Take a link e appearing exactly once in an edge-simple fundamental loop L. Condition on the sigma-algebra G_e of all *other* links. Every affected elementary plaquette contains e once; in four dimensions exactly six plaquettes are incident to e. Identify SU(2) with unit quaternions x∈S³, using the product Haar measure as reference. With the other links fixed, the normalized trace of any incident plaquette is a linear form a_p·x with |a_p|=1 (whether e occurs forward or inverse, because inversion is quaternion conjugation, an orthogonal linear map). Consequently its conditional probability density on S³ is
```
dν_κ / dσ(x) ∝ exp(β v·x),    v=Σ_(p∋e) a_p,
κ=β|v| ∈ [0,6β].
```
Here σ is normalized spherical measure. If v=0 this is Haar, with an arbitrary choice of axis. Otherwise rotate coordinates to align the first axis with v. The conditional loop trace X(L) is b·x for a unit vector b depending on the other links, since multiplication by unit quaternions and quaternion conjugation preserve the Euclidean norm.

Write Z=x₀ and R=1−Z. The density of R is proportional to
```
e^(−κ r) sqrt(r(2−r)),  0≤r≤2.
```
Conditional on Z, the remaining three coordinates are uniform on a sphere of radius sqrt(1−Z²). Thus the covariance in the aligned coordinates is diagonal with longitudinal eigenvalue Var(R) and three tangential eigenvalues E[R(2−R)]/3. For any unit b, the variance of b·x is at least the smaller of these two quantities. This description makes no choice of lattice gauge and assumes no flatness or typicality of the other links.

## 2. Uniform elementary bound at all coupling strengths

Set s=(1+κ)⁻¹∈(0,1]. Write D for the integral of the unnormalized R-density. Using e^(−κ r)=e^r e^(−r/s), sqrt(r(2−r))≤sqrt(2r), and sqrt(t)≤(1+t)/2, we have
```
D ≤ e² sqrt(2) s^(3/2) ∫₀^∞ e^(−t) sqrt(t) dt
  ≤ 16 s^(3/2).
```
In the last inequality one may use e²<8, sqrt(2)<2, and the integral bound 1 from the displayed elementary inequality.

Consider the disjoint intervals I₁=[s/8,s/4], I₂=[s/2,3s/4]. On both, r≤3/4, so sqrt(r(2−r))≥sqrt(r), and e^(−κ r)≥1/4 (as κs≤1). On I₁ we have sqrt(r)≥sqrt(s)/4; on I₂ we have sqrt(r)≥sqrt(s)/2. Multiplying these lower bounds by the interval lengths and dividing by D gives
```
ν_κ(R∈I₁) ≥ 1/2048,
ν_κ(R∈I₂) ≥ 1/512.
```
For independent R,R' with this law, Var(R)=(1/2)E[(R−R')²]. Counting both orders of the two disjoint interval events and using their separation at least s/4 yields
```
Var(R) ≥ (s/4)² /(2048·512) = s²/2²⁴.
```
On I₂ we additionally have r(2−r)≥s/2. Hence the tangential variance is at least s/3072 ≥ s²/2²⁴. Both covariance eigenvalues are bounded below by s²/2²⁴. This elementary conservative bound is useful even when κ is zero; it is not an optimal inequality.

As κ≤6β, this proves, pointwise in all conditioned link values, that
```
Varβ(X(L) | G_e) ≥ 1/[2²⁴(1+6β)²].
```

## 3. Large-β leading lower coefficient without assuming flat holonomy

A stronger asymptotic lower coefficient follows directly from the same one-link law. For κ>0 let Y=κ R. Its density, after dropping a common normalization factor, is
```
1_(0≤y≤2κ) e^(−y) sqrt(y(2−y/κ)).
```
For moments of degrees zero, one and two, the integrand is dominated by y^j e^(−y) sqrt(2y), integrable on [0,∞). Dominated convergence shows that the normalized first and second moments of Y converge to those of the Gamma(shape 3/2, rate 1) law: E[Y]→3/2, E[Y²]→15/4, Var(Y)→3/2. Therefore
```
κ² Var(R) → 3/2,
κ · E[R(2−R)]/3 → 1.
```
In particular, κ² times the smaller covariance eigenvalue tends to 3/2. This is only the large-κ asymptotic of the *single-link conditional law*, not a Gaussian limit for the full lattice measure.

To extract a bound uniform over all staples, do **not** assume κ→∞. Let ε∈(0,3/2). Choose K so that for every κ≥K the smaller eigenvalue is ≥(3/2−ε)/κ². For κ≤K, §2 gives the positive lower bound (1+K)⁻²/2²⁴. Since κ≤6β, the former range has eigenvalue ≥(3/2−ε)/(36β²). For sufficiently large β the latter range also has eigenvalue ≥ that quantity. Thus, uniformly over all other links and all eligible N,
```
liminf_(β→∞) inf_(0≤κ≤6β) β² min{Var(R), E[R(2−R)]/3} ≥ 1/24.
```
Taking κ=6β shows that 1/24 is sharp for this abstract worst-case covariance estimate; it is **not** asserted to be the exact coefficient of the actual Wilson witness variance.

## 4. Pass from the local conditional law to the coarse-centered witness

For any sub-sigma-algebra A contained in G_e, the law of total variance gives
```
Eβ[(X(L)−Eβ[X(L)|A])²] ≥ Eβ[Varβ(X(L)|G_e)].
```
The chosen W has a link (right0) used by no untouched coarse path, so C⊆G_right0. In fact right0 is contained in a coarse path, so this reasoning must **not** center W against Q. For each exterior detour trace H_jk the earlier parity certificate exhibits at least one link not used by *any* coarse path (and appearing once in the loop); thus Q⊆G_e and also C⊆G_e. The Lean geometry checks at N=16 certify all those link-incidence premises. By the same local no-wrap collision argument as before, they apply for even N≥16; this general-N identification remains handwritten.

Substituting the local bounds proves the claims in the opening statement, with no assumption of independence in the interacting exterior. Because each bound is pointwise in G_e, the averaging over the interacting measure cannot worsen it.

## 5. What this does and does not give

For a fine-exterior trace H and h=H−Eβ[H|C], h is still fine-exterior measurable. The conditional covariance lower-control formula is
```
t_N ≥ Eβ[gh]² / (Eβ[g²] Eβ[h²]).
```
The above calculation supplies lower bounds on each variance, not upper bounds or a nonzero covariance. A useful next step is therefore to prove a complementary upper scale for the variances, then obtain an actual β²-scaled mixed conditional moment or a different witness. No claim about large-volume weak coupling, (X), (D), fibre Poincaré, H1/H2 or the physical spectrum follows from the variance lower bound alone.

The proof uses standard local SU(2) Haar geometry and elementary inequalities. It should be read as a candidate analytic lemma specialized to the current obstruction calculation, not as a literature novelty claim.

## Reproducibility

Run `python research/check-conditional-variance.py` with mpmath (tested 1.3.0). The diagnostic compares 65-digit direct quadrature of the scaled density to the independent Bessel-ratio formula a=I₂(κ)/I₁(κ), λ_radial=1−3a/κ−a², λ_tangent=a/κ, with the continuous Haar limit 1/4 at κ=0. All ten κ values from 0 to 10,000 agreed to absolute tolerance 10⁻⁵⁰. At κ=10,000, κ² λ_min≈1.49992498875; at β=1024, κ=6β, β² λ_min≈0.0416632749966 (limit 1/24≈0.0416666666667). These are numerical checks of the one-link law, not certified numerical bounds or simulations of the actual lattice.

The Lean module `ConditionalVariance.lean` confirms the single-link multiplicity, visibility to C versus Q, six distinct linear staple factors, their analogues for all nine detours, and the exact arithmetic constants. The three central finite theorems report no axiom dependencies in Lean 4.37.0.
