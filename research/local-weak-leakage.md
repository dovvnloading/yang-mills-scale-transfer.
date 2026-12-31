# Relative-cube weak-coupling leakage test (research draft)

**Status:** candidate new analytic reduction/result for the *single-scale Wilson measure*, building on PR #3's handwritten variance estimates. The exact finite Dirichlet response is checked independently; the uniform conditional Laplace argument below still needs careful review and formalization. No claim about the sequence of pushed-forward laws, the collective (D) condition, or the physical mass gap.

## A local route that avoids convergence of the full coarse projection

Use the aligned geometry from exterior-leakage.md, with fine cube tails I=[2,6)×[0,4)^3 and N dyadic N≥max(16,log β). Let F be the sigma-algebra of all exterior fine links. C is the sigma-algebra of untouched coarse paths, with C⊂F. Denote P_A=Eβ[·|A] and g=W−P_C W for the original 2×2 trace W. Pick the single exterior positive link
```
e = ((1,0,0,0), direction 1).
```
Both endpoints are outside the fine cube. Its transverse x coordinate is odd, so no straight length-two coarse path uses it. Let F0 contain every exterior link except e. Then C⊂F0⊂F. By nested orthogonal conditional projections and total variance,
```
||P_F g||² = ||P_F W−P_C W||²
           ≥ ||P_F W−P_F0 W||²
           = Eβ Varβ(P_F W | F0).
```
The right side depends on the response to e when all other exterior links are held fixed. The numerator can be bounded below without identifying a limiting full C-projection. This does not use a full one-link Gibbs residual of an exterior loop: such a residual against all *other* fine links is orthogonal to W and C and has exactly zero mixed moment. Here the fine-interior links remain unobserved.

## 1. Local relative gauge and exact conditional law

Let J be all 1024 positive links with tail in I. The fixed-transverse external link e is not in J. Take a fixed nonwrapping open box B with coordinates x0=0,…,7 and x1,x2,x3=−2,…,5 in a lifted local coordinate chart. All plaquettes incident to J∪{e} lie in B, including those with negative transverse coordinates. No such local geometry changes on N≥16.

Within B the graph of F0 links has one connected component containing the exterior vertices and all vertices on a lower face of the cube; its only isolated vertices are
```
Vfree = [3,6) × [1,4)^3    (81 vertices).
```
A direct connectivity proof: every vertex outside I can move along coordinate paths to a common exterior corner while keeping one coordinate beyond an I face. Each inside vertex on a lower face is incident to an incoming exterior link. Removing e does not disconnect the exterior, since its three-edge detour toward x=0 lies entirely outside I. The remaining inside vertices have no incident F0 link. Independent enumeration verifies B's F0 connected component has 4015 vertices and 81 isolated vertices.

Choose a deterministic spanning tree of the connected F0 graph in B. Its gauge transformation is F0-measurable and makes the tree links identity. Extend the transformation to the remaining lattice vertices arbitrarily (all current action factors are gauge invariant). Gauge-fix the 81 interior tree edges T by taking the predecessor edge in direction 0 entering each vertex of Vfree. These edges lie in J, and form a forest attached to the lower x face. Internal gauge changes leave F0 and e unchanged. The relative tree gauge changes variables using product Haar, and all 81 interior gauge variables integrate to one for invariant observables. This leaves 943 unknown interior links plus e. The conditional law given F0 has exactly the product Haar density on these 944 links weighted by exp(−β Σ D_p) over the 2309 incident plaquettes. All unaffected action factors cancel; no global exterior distribution is assumed.

At boundary values equal to identity, this local action has a unique zero in relative gauge: if every affected plaquette is identity, then every plaquette in the rectangular B is identity (the others involve only fixed components). Flatness on a rectangular grid gives a pure gauge connection, by elementary plaquette path moves or the axial triangular construction. Identity values on the connected exterior F0 graph and on T imply that the vertex gauge potential is constant on all B, so every unknown link is identity. This also holds if e is fixed to identity and excluded from the unknown list.

## 2. Uniformly tight boundary data in the *actual* Wilson measure

For each fixed exterior link in B after the exterior tree gauge, its group value is, up to conjugation, a product around the closed loop consisting of that link plus the exterior tree return path. Because B is a finite simply connected box, each fixed loop word contracts by a finite sequence of elementary plaquette detours/backtracking, not necessarily staying in the exterior. Chordal triangle inequality therefore bounds its distance to identity by a finite sum of sqrt(2D_p) in B. This is an inequality on the actual configuration, not an independence claim.

PR #3's real-deficit exponential bound implies uniform expectation of βD_p and indeed all fixed moments of βD_p in the stated regime. Every fixed gauge-transformed exterior link then has uniformly bounded Eβ[β|U−1|²] (using Cauchy-Schwarz on a bounded number of detours). The number of exterior links in the affected finite action is fixed. Markov and a union bound give a fixed M <∞ such that the F0-measurable event
```
Gβ = { max_(relevant fixed links) sqrt(β)|U−1| ≤ M }
```
has probability at least 1/2, uniformly in sufficiently large β and the allowed N. This avoids any assumption of a global gauge fixing or a distributional limit of global holonomies. On Gβ, for sufficiently large β the fixed links lie in the positive quaternion chart with scaled imaginary coordinates b in a fixed compact set. Root gauge transformations act by simultaneous conjugation; all scalar quantities are unchanged.

## 3. Finite relative Hessian and exact nonzero response

Orient each elementary plaquette (i,j), i<j, and use its signed incidence row with + + − − orientations. On the affected plaquette set define D as the 2309×943 incidence matrix of the free interior links J\T, and d as the column corresponding to e. Let w be the incidence vector of W on interior free links; exactly its two right boundary links occur positively, and w_e=0. Exterior fixed contributions will be written c(b) in the plaquette rows and q(b) in the W circulation.

Both DᵀD and [D d]ᵀ[D d] are positive definite. Indeed, a vanishing linear curl with zero exterior (excluding e when e is unknown) extends to a closed real 1-cochain on the rectangular B. Such a cochain is a gradient (by elementary path deformations). Zero values on the connected F0 graph and the forest T force the potential to be constant everywhere, so the cochain is zero. This is the linear analogue of the unique flat relative configuration in §1.

The quadratic Gaussian density for one imaginary component of the scaled variables x,y (interior-free and e, respectively) is proportional to
```
exp(−1/2 ||D x + d y + c(b)||²).
```
Completing the square on x gives:
```
K = DᵀD,
s = dᵀd − dᵀD K⁻¹Dᵀd >0,
a = −wᵀ K⁻¹Dᵀd.
```
The scalar response a is the coefficient of y in the conditional mean of the W circulation, with the original W containing no e. It is a rational number, and an exact modular computation at prime 1009 verifies det(K) ≡106 and a ≡426 (nonzero), with the modular solution satisfying Kx=Dᵀd. Independently a double-precision sparse solve gives a≈0.206971300570985 and s≈5.77519837505604. This is a deterministic local Gaussian calculation, not a full Wilson simulation, and the nonzero test is exact modulo the prime. A second exact calculation reconstructs a common positive denominator d0 and integer vector z satisfying Kz=d0 Dᵀd. All 943 sparse integer residual equations were verified by an independent pure-Python script, without modular arithmetic or floating point. It gives a=r0/d0 with r0=221082521411427015778032917427074428210736394681056955405714144390608081619136 and d0=1068179601720201949772920819579622893999714920623471135065121381662055527890228; exact integer multiplication shows 5 r0>d0, so a>1/5.

The shared covariance of the three scaled components is diagonal because the quadratic action is a sum of three identical real quadratic forms. Hence Y, the scaled coordinate of e in this conditional Gaussian, has independent components of variance σ²=1/s and mean μ(b) linear in the fixed boundary values. The W circulation Z has conditional mean m(b)+aY and constant conditional covariance τ² I₃. This *local conditional model* is not the earlier global gauge-fixed free-field surrogate.

The exact rational lower bound a>1/5, together with s≤dᵀd=6, gives an explicit positive lower constant without using floating-point rounding:
```
η = (3/2) a^4/s² > 1/15000.
```

## 4. Uniform relative Laplace limit at bounded boundary values (handwritten)

Parameterize all unknown SU(2) quaternions close to identity by (sqrt(1−|u|²),u). The normalized Haar density in this chart is smooth positive near zero. Use the same chart for each fixed exterior link on Gβ, writing its imaginary part as b_l/sqrt(β). The number of unknowns and affected plaquettes is fixed; the action is smooth in these coordinates.

With b_unscaled small, the local action at u,b_unscaled=0 has quadratic part 1/2 ||[D d]u+c(b_unscaled)||², independently in each of the three imaginary components. It has zero constant and linear terms. Positive definiteness of the interior relative Hessian and Taylor's theorem give constants δ,c,C>0 such that for |u|,|b_unscaled|≤δ,
```
S(u,b_unscaled) ≥ c|u|² − C|b_unscaled|².
```
For example first bound S(u,0) below using the positive Hessian; the variation of its b-gradient has size O(|u|+|b_unscaled|), and complete the square. Outside this chart, uniqueness of the zero at boundary identity and compactness give a strictly positive lower action, uniformly for small b_unscaled. Thus for scaled u=X/sqrt(β), bounded b, the local weight is dominated in the chart by exp(−c|X|²+CM²) times a bounded Haar Jacobian, and outside is exponentially small even after multiplying by polynomial powers of β. The scaled local partition has a positive uniform lower bound from its integral over a fixed compact ball, by Taylor's theorem. On every bounded X set the scaled Taylor expansion converges uniformly for b in its compact set. Splitting compact and tail regions proves uniform convergence of normalized fixed polynomial moments to the finite Gaussian model in §3. This is a relative local Laplace argument with fixed dimension, not convergence of the entire lattice, and is independent of N. The full justification and constants still need formal review.

In particular Vβ=β(1−W) converges in these conditional moments to V=|Z|²/2: the quaternion product in the chart has first-order imaginary part equal to the signed circulation, and the exact identity |Im U|²=2(1−X(U))−(1−X(U))² gives the trace expansion. A telescoping chordal inequality bounds Vβ by a quadratic of the scaled coordinates in the chart, and globally Vβ≤2β; so tail terms remain controlled. For the exterior observable
```
Tβ = | sqrt(β) Im(U_e^gauge) − μ(b) |²,
```
the analogous polynomial moment convergence holds to |Y−μ(b)|². This observable belongs to F because the gauge and μ(b) depend only on F0, and e is revealed by F. It is gauge invariant in the sense that a change of exterior root gauge rotates both vectors together. No limiting conditional expectation is assumed: the argument only needs first and second moments and the mixed-product moment under the conditional law given F0, all covered by the domination above.

## 5. Candidate nonvanishing leakage in growing dyadic boxes

In the local Gaussian model write Y=μ+Y0, Z=m+aY+R with independent centered Gaussian R. Then T=|Y0|² has variance 6σ⁴. Direct centered Gaussian moment calculation (odd moments vanish) gives
```
Cov(V,T)=3 a² σ⁴,
Cov(V,T)²/Var(T)=(3/2) a⁴ σ⁴=η.
```
Both numbers are independent of the conditional boundary shift. In particular η is nonzero. From §4 the corresponding covariance and variance under the *actual conditional Wilson law* approach those quantities uniformly on Gβ. Therefore for sufficiently large β, the conditional projection inequality implies on Gβ
```
Varβ(P_F Vβ | F0)
  ≥ Covβ(Vβ,Tβ | F0)² / Varβ(Tβ | F0)
  ≥ η/2.
```
The equality underlying the inequality is the tower property Cov(P_F Vβ,Tβ | F0)=Cov(Vβ,Tβ | F0) because Tβ is F-measurable; ordinary conditional Cauchy-Schwarz supplies the bound. This does not interchange any conditional expectation with a limit.

Average over Gβ with probability ≥1/2. The nested projection identity at the start and P_F Vβ=β(1−P_F W) give
```
β² ||P_F g||² ≥ η/4 > 1/60000.
```
PR #3's matching upper bound for β²||g||² in the stated joint regime is finite and volume-uniform, say C_W. Hence the proposed conclusion is
```
liminf_(β→∞) inf_(N dyadic, N≥max(16,log β))
  ||P_F g||²/||g||² ≥ η/(4 C_W) >0.
```
This is an actual Wilson-measure candidate obstruction to making this named squared (X) exterior-information witness vanish at weak coupling along growing dyadic tori. It is not yet Lean-formalized or independently peer reviewed; it rests on the earlier handwritten upper variance estimate and the relative Laplace argument, both requiring review. It does not show small (X) fails for every blocking choice or for the actual recursively pushed-forward laws, which need not be Wilson, and it does not refute the full split inequality, establish (D), H1/H2, or settle the mass gap. The distinction is essential.

## Next verification

1. Kernel-certify the local geometry, relative forest and full rational response residual without an excessive proof-check resource cost (the exact sparse integer residual is already independently verified outside Lean).
2. Formalize the conditional Haar gauge disintegration and uniform Laplace estimate. Specifically ensure all relevant boundary fields are F0-measurable after the exterior gauge and confirm the unique relative minimum of the full affected-plaquette action at boundary identity.
3. Recheck the use of PR #3's site reflection/moment estimate, and translate this named-witness obstruction carefully into the exact scale-transfer assumptions and the difference between single-scale Wilson and actual pushed-forward laws.


## Reproduction and exact proof boundary

Run `python3 research/verify-relative-response.py research/relative-response.json YangMillsScaleTransfer/RelativeResponse.lean`. This standard-library-only checker recomputes the sparse incidence-curl residual directly for each of the 943 free links, verifies the rational response inequality a>1/5, and checks that the corresponding Lean literal entries match. It does not trust the numerical solver or modular reconstruction. The required proof gate runs this check as an additional condition, without changing the six-kernel Lean verification or negative controls. The full matrix solve is **not** kernel-formalized; a direct large computational proof exceeded local memory, so the Lean module checks the named geometry and the exact arithmetic on the already independently verified two entries. No unchecked assumptions are inserted into Lean. Local Lean 4.37.0 build of 15 jobs passed; the three principal finite geometry/arithmetic declarations report no axiom dependencies.

The exploratory SciPy solve and modular response check can be reproduced with `python research/check-relative.py` (NumPy, SciPy). The exact JSON certificate can also be regenerated from that output by `python research/reconstruct-relative-response.py` (NumPy, SymPy). The included standard-library verifier is the authoritative independent exact check of the supplied vector. Numerical values of s and η are merely sanity checks; the inequality η>1/15000 uses the exact a>1/5 and the analytic elementary bound s≤6.
