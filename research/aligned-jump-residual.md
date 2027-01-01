# Direct JUMP: discharge coarse information and collective interference on the diagonal

**Analytic candidate on selected SU(2) tori, not a full JUMP proof.**
The preceding diagonal criterion asks for just one raw-to-length-b jump.
Here we pay its actual coarse contribution and its aggregate fine/coarse
cross term, with no uniform fixed-V fibre assumption. The missing work is
now a single raw residual energy bound. We also relate that bound to
the explicit local law left after integrating path interiors.

## 1. Actual grid-aligned joint updates

Let the raw torus side be L, b>=4 divide L, K=L/b, n>=2 with
K>=2n+4 even. Put m=bn. Use the chosen diagonal of
diagonal-physical-transfer: L=6R_k n_k, m=n_k, b of order k² (dyadic),
n=m/b. All norms below are with respect to the actual fresh Wilson
law mu at beta, or its actual marginals where stated. V=c_b(U) is the
length-b straight product and Q=E[.|V].

For each coarse n-tail cube B_y, let C_y=bB_y be its raw lifted
tail cube of side m, the union of complete b^4 raw tail cells.
Let F_y be the raw exterior of C_y, and G_y the coarse products
whose tails are outside B_y. Every positive coarse edge based
in B_y has **all b of its raw tails in C_y**, including its last
edge even if its head exits C_y. Paths outside B_y have no raw
tail in C_y. Thus G_y is measurable from F_y. No gauge frame,
hidden tree or coarse products inside B_y are fixed.

Define P_y=E_mu[.|F_y], R_y=E[.|G_y] on the actual coarse law,
and the normalized *aligned* raw form

    E_b(f) = n^(-4) sum_(y on coarse torus) ||f-P_y f||².

This normalization is essential: there are K^4 origins, and each
raw tail belongs to n^4 of the aligned blocks. In contrast, the
unrestricted physical form D_raw,m+b uses every raw origin and
normalization (m+b)^(-4). Every raw cube of side m+b at origin x
contains the aligned cube at coordinatewise b ceil(x/b). Each
coarse origin has b^4 preimages among the raw origins, also at
the periodic seam. Conditional variance monotonicity gives

    D_raw,m+b(f) >= (n/(n+1))^4 E_b(f).                 (GRID)

This changes the physical cube side by only b a_k, which tends to
zero on the chosen diagonal. The finite-torus covariance argument
can also use a cover of aligned cubes directly (below).

## 2. Coarse exterior information for the direct raw jump

Use v7 Lemma 163 and Theorem 160 at the original raw beta: let I
be every length-b path's b-2 interior links, let W be all
complementary raw links. No plaquette contains two links of I.
Conditional on W, the I links have independent raw one-link
Wilson laws. Each V_e is therefore independent of other V's
given W, with a conditional density relative Haar within eta
of one, where

    eta=48(1+6 beta)^2 (4 beta/(4 beta+1))^(b-4).

This is the published product representation; independence is
not asserted after averaging W. For any aligned cube C_y, given
W,F_y, all path interiors used for V inside B_y are unobserved
and independent with the same conditional laws. Outside path
interiors may be observed but are independent of these given W.
It follows that the law of V_inside given W,F_y is product
with these bounds. Conditioning down to F_y, or to G_y, yields
mixtures of such laws. For either, each sequential conditional
density given previously exposed inside coarse products is still
between 1-eta and 1+eta. The same is true with arbitrary
exterior W, so no small field or coarse-calm restriction is used.

As in deep-exterior-information, conditional chi-square between
the two entire inside densities, integrating the last coordinate
first, is bounded by

    rho² = (1+4 eta²/(1-eta))^(4 n^4) - 1

for eta<1. For any coarse h with R_y h=0, conditional
Cauchy-Schwarz and the tower property give

    ||P_y h||² <= rho² ||h||².                          (RAW-X)

This is the individual exterior information for the actual raw
length-b step (not merely for deep input-stage laws). On the
chosen diagonal b>=A(k+1)^2 as in the preceding note, eta decays
enough that (L/b)^4 eta ->0, and in fact exponentially in k.
Since n<=L/b, rho first tends to zero exponentially
in k: use (1+a)^d<=exp(da), and 4n^4 eta² is then exponentially
small. Put Lambda=(K/n)^4=(L/m)^4=(6R_k)^4.
R_k grows polynomially, so rho sqrt(Lambda) ->0. This is the
exact regime allowing the otherwise prohibited ambient Cauchy
factor to be harmless. At fixed cutoff and unbounded L it is
not controlled.

## 3. Direct aggregate JUMP bound without a fixed-V gap

Decompose f=g+u, g=Qf and Qu=0. Write h_y=g-R_y g. This
coarse residual is centered given G_y and R_y g is fixed by
P_y. Because P_y is an orthogonal projection and u is
orthogonal to every coarse function,

    <(I-P_y)u,(I-P_y)g> = -<u,P_y h_y>,
    ||(I-P_y)g||² = ||h_y||² - ||P_y h_y||².

The second equality is Pythagoras; in the first the dropped
R_y g term is exactly orthogonal (and G_y is inside F_y).
Using RAW-X and Cauchy-Schwarz over y, we obtain

    E_b(f) >= E_b(u)+(1-rho²)D_c,n(g)
                 - 2 rho sqrt(Lambda) ||u|| sqrt(D_c,n(g)).

Choose t=rho sqrt(Lambda) (the zero case follows directly).
Young's inequality gives

    E_b(f) >= E_b(u) - t||u||²
                        + (1-rho²-t)D_c,n(g).         (ALIGNED-JUMP)

This is an actual all-L² **joint** estimate including the
aggregate discarded cross term. In particular the coarse
coefficient tends to one and the additive variance defect
t tends to zero on the selected tori. It does not demand F
of the actual fixed-V law; neither V nor W is frozen in
E_b(u). The formerly open deep collective response is
irrelevant to this aligned direct-jump comparison.

The remaining exact analytic target is

    E_b(u) >= a_* ||u||² for every real gauge-invariant
             u with E[u|V]=0, uniformly on the diagonal.  (RESIDUAL)

If it holds with a_*>0, ALIGNED-JUMP and GRID yield JUMP
with any sufficiently small fixed positive constants (and raw
cube side enlarged by b, harmless in physical units). Alternatively
use the actual BP on the aligned form directly. To see the
covariance step still valid without GRID: use cover B_z of
**side 2m** with anchors on the m-grid; partition the aligned
b-grid origins into n^4-origin coarse cells around those anchors.
The same projection gap dominance, 81 colors and physical
support propagation of diagonal-physical-transfer follow.
This avoids any need that L/(m+b) be a multiple of three.

RESIDUAL is weaker than requiring fixed-V fibre coercivity
uniformly in every coarse sector. We have not proved it.
It is not allowed to infer it from the small t or from Haar
coarse BP. This is a genuine remaining raw local relaxation
problem on the actual gauge-invariant coarse-centered functions.

## 4. An exact local elimination of path interiors

The residual problem cannot simply be declared paid by knowing
that the V law tends to Haar. We can identify the raw bulk
that is left. Let zeta be the W marginal, W all raw links
except the independent length-b path interiors I. As no
plaquette uses two I links, integrating I yields the positive
finite-range law

    d zeta(W) proportional to
      exp(beta sum_(plaquettes entirely in W) Re P_p(W))
      product_(i in I) Z(beta |s_i(W)|) dHaar_W.

Here s_i is the quaternion sum of the six staples at that
raw link, all composed of W links; Z(kappa) is the Haar
normalization of a one-link spherical tilt. Terms may also
include irrelevant normalization constants. This is local
in the raw tail geometry (each staple uses links within
one site of i; their union has bounded diameter), not a
new unknown nonlocal effective action. It changes only
near path interiors. We do not claim this marginal
is high-temperature; it retains almost all raw links.

Define A_y=W intersect C_y, and D_W(h) the normalized
n^-4 sum of conditional variances of h(W) given W outside A_y
under zeta. Let J_y be the set of all I links whose
conditional W-dependent staple uses any W in A_y, together
with I intersect C_y. They lie in the one-tail enlargement
of C_y because a shared plaquette has tail diameter one.
Let C_y^+ be the raw cube obtained by adding one full b-cell
on every side to C_y, side b(n+2); it contains A_y and J_y
and is nonwrapping in a lift since K>=2n+4. Define
E_b^+(f) as the corresponding enlarged aligned form with
the same n^-4 normalization. The raw physical widths of both
families tend to the same positive constant on our diagonal.

Conditional on W_out=A_y^c in W, the I coordinates outside
J_y have a product law depending only on W_out. Hence they
are independent of W_A conditional on W_out, under the
**actual** joint law. If we resample A_y plus J_y while
holding W_out and I_rest fixed, the W_A marginal of that
conditional law equals the zeta heat bath given W_out.
The large raw cube updates at least these coordinates;
conditioning further can only reduce variance. Total variance
and Jensen therefore give, for every raw L2 f,

    E Var(f | raw exterior C_y^+)
      >= E Var(f | W_out, I_rest)
       = E Var(f | W, I_rest)
         + E Var(E[f|W,I_rest] | W_out,I_rest)
      >= E Var(f | W, I outside C_y)
         + E_zeta Var(H | W_out), H=E[f|W].

The second inequality for the first term uses I_rest contained
in I outside C_y. For the second term, at fixed W_out,
I_rest has a law independent of W_A; averaging the functions
E[f|W,I_rest] over I_rest gives H(W). Variance as squared norm
of the centered projection is convex in these functions.
This also works when I or W shares boundary plaquettes,
because J_y includes every affected interior link.

Summing over y pays all product variance conditional on W:
each nonconstant orthogonal product component across I
coordinates is hit by at least n^4 blocks. Thus exactly

    E_b^+(f) >= E Var(f|W) + D_W(H).                     (ELIMINATION)

Unlike a conditional product argument imposed on the physical
law, this is a lower bound on **unconditioned raw heat baths**,
using the true finite-range geometry and no high-probability
events. If zeta has a uniform positive D_W gap on gauge-invariant
tests, ELIMINATION implies a uniform raw BP with gap at least
min(1,omega_W) on the enlarged aligned blocks, and hence on
raw all-origin cubes of side m+3b after the same GRID argument.
Gauge equivariance of integration ensures H is gauge invariant.
The diagonal covariance route applies with the harmless
width enlargement: for each m-grid anchor z, all enlarged cubes
C_y^+ for the n^4 aligned origins in the m-cell at z lie in a
raw 3m-tail cube starting at z-b (the union has width at most
2m+b). Its conditional energy dominates their normalized mean.
Use the same m-grid anchors and color by residues mod 6, since
L/m is a multiple of 6 on the selected tori. Noncommutation
is possible only when each cyclic grid-coordinate distance is
at most 3 (degree <=7^4-1). The resulting 6^4 layers still
have a constant physical support propagation bound; the
diagonal covariance-to-spectrum argument goes through with
changed finite constants, without a divisibility assumption on
m+3b. Conversely for any W-measurable h,
E_b(h)<=D_W(h), since the raw exterior includes W_out. Uniform
BP of the raw aligned form would imply that of zeta at the
same width. No such gap for zeta is obtained here.

## 5. The residual is essentially the local off-path marginal gap

A sharper necessity for the selected diagonal residual uses
the full product likelihood given W. Given W, all V coordinates
have densities within eta of Haar; given no W they have mixture
density with the same sequential envelope. The same chi-square
iteration over all 4K^4 coarse links gives

    sigma² = (1+4 eta²/(1-eta))^(4 K^4)-1 -> 0

exponentially on the chosen sequence. For any centered coarse
g, ||E[g|W]||² <= sigma² ||g||²; by duality of conditional
expectations, for any centered W-measurable h,

    ||Qh||² <= sigma² ||h||².

In particular Qh carries negligible variance even when h
depends on the raw bulk globally. Also E_b(Qh)<=Lambda||Qh||²
by the projection norm bound. If RESIDUAL were known, take
u=h-Qh, use ||u||²=||h||²-||Qh||², and the triangle
inequality for the energy seminorm:

    sqrt(D_W(h)) >= sqrt(E_b(h))
       >= sqrt(E_b(u))-sqrt(E_b(Qh))
       >= [sqrt(a_* (1-sigma²))-sqrt(Lambda) sigma] ||h||.

For large k the bracket is positive and tends to sqrt(a_*);
thus RESIDUAL would imply uniform local W marginal BP on
the selected diagonal. The converse via ELIMINATION uses a
one-cell buffer and yields the needed physical raw BP directly
(so no need to force a length-b JUMP at exactly m).

This identifies the remaining global relaxation problem on
a concrete finite-range marginal law, instead of deep mixed
posterior scores or a uniform frozen-coarse fibre gap. The
near-independence estimate also explains why taking smoother
coarse products alone cannot solve the residual: almost every
W fluctuation is discarded. We must prove the local block gap
for this actual marginal (or directly RESIDUAL), and the
compatible nontrivial continuum construction. These obligations
are not solved in this note. At fixed cutoff the all-volume
collective estimate remains open. The explicit direct coarse
and cross comparison is restricted to the selected diagonal,
and nothing here is a kernel-formalized probability theorem.

Prior art: v7 Lemma 163 and Theorem 160 supply independent path
interiors and smoothing; Theorem 114 gives F/X/D abstract
interface. The local conditional chi-square step is the known
operator bridge (Polyanskiy–Wu arXiv:1508.06025). The specific
new scope is the aligned actual raw collective comparison and
local off-path marginal elimination/necessity on the chosen
diagonal; no priority claim about projection decomposition.
