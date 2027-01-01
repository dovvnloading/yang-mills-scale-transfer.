# Volume-dimensional scalar curvature relaxation on isotropic windows

**Analytic candidate extending SCORE-GAP, not the full W gap.** The
same isotropic Wilson law, geometric diagonal and good coupling
windows are retained. We use a single hypercube-centered scalar so
that the total-action susceptibility controls all its momenta. No
unproved bound for a separate orientation or anisotropic tuning is
needed. An actual W block-energy estimate then applies to a subspace
with dimension proportional to L^4, including all time frequencies
and signed spatial profiles in a fixed parity-sampling band.
Cross-terms with arbitrary other nonlinear W tests remain open.

## 1. A single scalar that is symmetric in all transfer directions

Let L,b,K,n,m, beta, W and the dense product projection T_H be exactly
as in [curvature-score-relaxation](curvature-score-relaxation.md).
Write D_{ij}(z)=1-Re P_{ij}(z) for a positive oriented raw plaquette
of axes i<j and lower corner z, and N=L^4. Define

    C_x = (1/4) sum_(i<j) sum_(u in {0,1}^{complement of {i,j}})
                            D_{ij}(x+u).

The inner sum consists of four parallel plaquette faces of the
elementary 4D unit cell with lower corner x. Every plaquette belongs
to exactly four cells, including at the periodic seam, so
sum_x C_x=S, the full scalar Wilson deficit. Summing C_(t,y) over transverse y gives exactly the earlier s_t, so spatially constant profiles recover the preceding time-profile subspace. Reflection across the
middle of that cell in ANY axis preserves its set of faces with
multiplicities (inversion/conjugation preserves Re P). This symmetry
is the reason to average faces. It would not hold for the scalar
sum of six plaquettes all based at a common lower corner.

For any direction j used as transfer time, write x=(t,y) with
three transverse coordinates y. C_(t,y) uses links in the step
from t to t+1 only. It is invariant under swapping those two spatial
slices and inverting the temporal links, while leaving y fixed.
For a fixed transverse lattice momentum p_perp, let

    g_t = sum_y exp(i p_perp dot y) (C_(t,y)-E C_(t,y)).

Use the positive periodic pure-gauge transfer T_beta from the
[previous score note, section 2](curvature-score-relaxation.md),
the standard construction of [Luscher](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf).
It can use any one of the four axes since the law is isotropic.
Define B_p by inserting g_t in one step kernel before integrating
that step's temporal links. The real reflection-symmetric cell
score means its complex kernel is *symmetric under transpose*;
complex conjugation changes p_perp to -p_perp. Therefore the
insertion for conjugate g_t is B_p^*, not necessarily B_p.
In particular no cyclic equality of commutative matrices is assumed.

For r=1,...,L-1 distinct-step insertion in the actual periodic
finite-volume trace gives

    a_j(r) = E[conj(g_0) g_r]
           = Tr(B_p^* T_beta^(r-1) B_p T_beta^(L-r-1))/Tr(T_beta^L)
           >=0.

The numerator is a Hilbert-Schmidt squared norm, since T_beta>=0.
At r=0 use the actual E|g_0|², not two insertions in a single kernel.
The trace formula includes adjacent and wrapped steps. No lower
bound on the spectrum of T_beta is used.

Let X_p=sum_x exp(i p dot x)(C_x-E C_x). Translation invariance gives

    E|X_p|² = L sum_r exp(i p_j r) a_j(r)
             <= L sum_r a_j(r)
             = E|X_(p with p_j=0)|².

The left side is real and nonnegative; the inequality follows by
the triangle inequality with the nonnegative coefficients above.
The observable is the SAME C_x for every transfer direction.
Repeat this operation for all four coordinates, leaving the
remaining transverse momenta fixed at each step. This bounds
E|X_p|² by Var_beta(S) at p=0, without passing to any separate
orientation covariance. Distinct whole four-dimensional momentum
modes of this raw translation-invariant field are orthogonal.

Thus for any real spacetime profile w(x) on the torus, Fourier
Parseval and the earlier window susceptibility give

    Var_beta(sum_x w(x)(C_x-E C_x))
         <= Var_beta(S)/L^4 sum_x |w(x)|²
         <= 16 c0 / beta² ||w||_2²            (CELL-SUSCEPTIBILITY)

at every beta in the prior good set G_B. This is the very same
set (at least half of each relative window [B,2B]), with the
same c0. It does not assume that the individual orientation
susceptibilities are bounded by the total; orientation
cross-covariances could cancel and that argument would be invalid.

## 2. Exact independent W-link dissipation for signed profiles

Fix direction 0 as temporal only for the energy estimate. Select
every positive temporal link with all three transverse site coordinates
odd. For each t they occupy exactly L³/8 sites. Since b is even,
none lies on a deleted path. No plaquette contains two selected
links (a temporal neighbor differs in one transverse coordinate
by one), and no plaquette incident on any selected link contains
any I link. Indeed the parallel temporal link still has two odd
transverse coordinates; each incident spatial link has two OTHER
odd spatial transverse coordinates. These are not multiples of b,
so the original sparse path conditions cannot hold. This argument
includes seam coordinates because L is a multiple of the even b.

Let

    F_w = sum_x w(x)(C_x-E C_x),
    Z_w = E_mu[F_w|W].

The coefficient of D_{ij}(z) in F_w is

    c_{ij}(z) = (1/4) sum_(u in {0,1}^{complement of {i,j}}) w(z-u).

In particular each orientation's coefficient array is a convolution
average of w and has squared norm at most ||w||_2². For a selected
temporal link e with tail x, let s_e(w)=sum_{p incident e} c_p a_p
be its weighted staple vector; a_p is the unit real quaternion
coefficient of U_e in Re P_p. Condition on all W except the selected
links in an aligned W cube. Their laws are independent raw spherical
tilts, just as in the previous score estimate: conditioning on I
as well gives independent one-link laws not depending on any I,
and the tower property removes that conditioning. All projected
plaquettes with a deleted I link have their W support in that
link's staple collar and do not depend on selected links. Thus
Z_w is additive as a function of the selected links, with term
-s_e(w) dot U_e at e, up to a constant.

Reuse the uniform one-link covariance floor of [conditional-variance,
sections 1-3](https://github.com/dovvnloading/yang-mills-scale-transfer./blob/47b65dbd3449f849f7fc4a72b75d325327ae3eb8/research/conditional-variance.md).
For sufficiently large beta it bounds the minimum covariance
eigenvalue by 1/(48 beta²) uniformly over kappa<=6 beta (half its
candidate asymptotic lower coefficient 1/24); the elementary
bound at all beta would also suffice with a smaller constant.
This is needed for arbitrary signed weighted staples, not just
a radial vector. Conditional variance at e is at least

    |s_e(w)|²/(48 beta²).

Conditional-variance monotonicity and independence, followed by
the n^4 aligned cover count per selected link, give

    D_W(Z_w) >= (1/(48 beta²)) sum_selected e E|s_e(w)|².   (W-LINK)

We cannot assume w has a fixed sign or that all staples align in
each configuration. Instead let d_e=sum_incident p c_p and use
the exact actual-field scalar relation

    s_e(w) dot U_e = sum_incident p c_p (1-D_p) = d_e-r_e,
    r_e=sum_incident p c_p D_p.

Since |U_e|=1 and (d-r)^2 >= d²/2-r²,

    sum_selected E|s_e(w)|²
       >= (1/2) sum_selected d_e² - sum_selected E r_e².

The latter error uses only the actual energy expectation bound of
the previous score note, E D_p <= c0/(3 beta), which holds at
every sufficiently large beta with L>=log beta. Since 0<=D_p<=2,
Cauchy-Schwarz over the six incident plaquettes gives
E r_e² <= 6 sum_incident c_p² E D_p²
        <= (4 c0/beta) sum_incident c_p².
Each temporal plaquette is incident to at most one selected link.
Summing and using the three temporal orientation convolution bounds,

    sum_selected E r_e² <= (12 c0/beta)||w||_2².             (DEFICIT)

No probability restriction, conditional small-field event or
assumption of independent staple orientations has entered.

## 3. A volume-dimensional curvature sector: exact parity sampling

For temporal e at x, the six coefficients sum to one scalar
convolution. Each of the three planes has the two adjacent
plaquettes, and each coefficient averages its two complementary
transverse axes. Adding the two in a plane gives twice the average
over all three spatial axes; therefore

    d_e = 6 A_sp w(x),
    A_sp w(x)= (1/8) sum_(v in {0,1}^3) w(x-(0,v)).

Require spatial momenta strictly in (-pi/2,pi/2) along axes 1,2,3,
with NO restriction on temporal momentum. Allow every real profile
with this Fourier support. There are L(2 ceil(L/4)-1)^3 real
dimensions (frequency conjugate pairs count as two real coordinates;
self-conjugate modes count once). This is >=L^4/64 for L>=4 and
asymptotic to L^4/8. The band is chosen to preclude aliasing, not
as a small-field condition on configurations.

For any spatially band-limited array f at a fixed time, exact
sampling on the odd spatial sublattice gives

    sum_(y all odd) |f(y)|² = (1/8) sum_y |f(y)|².

Proof: summing Fourier cross-products over each odd axis removes
all differences except zero or a multiple of L/2 in frequency
indices. Strict band membership forbids a nonzero such difference.
The diagonal terms have sample fraction 1/8. At the Nyquist
boundary this reasoning would fail (a sinusoid can vanish on the
sampled parity); we use the strict band. The convolution A_sp
preserves the band, and its multiplier has squared modulus
prod_(i=1)^3 cos²(p_i/2)>=1/8. Consequently

    sum_selected d_e² = (36/8)||A_sp w||_2²
                     >= (9/16)||w||_2².

Apply DEFICIT and choose beta sufficiently large, independent of
volume and w, so that 12 c0/beta <=9/64. Then
sum_selected E|s_e(w)|² >=9/64 ||w||_2².
W-LINK now proves at every such beta, not merely in G_B,

    D_W(Z_w) >= 3/(1024 beta²)||w||_2².                    (CELL-ENERGY)

Since projection to W contracts L2, CELL-SUSCEPTIBILITY gives
a strictly positive uniform Rayleigh bound for all these profiles
at the previous good isotropic couplings.

## 4. Remain inside the genuinely curvature-bearing complement

Each centered projected raw plaquette f_p=E[D_p-E D_p|W] has W
support of at most 21 links, by the exact one-link elimination
formula (or four if all its links already lie in W).
It reads at most 21 per dense path and its norm is <=2. Apply
[the CURVATURE projection estimate](off-path-dense-transport.md)
with fixed s=21 to obtain ||T_H f_p||<=2 epsilon_21.
The absolute sum of the six orientation coefficient arrays in
F_w is at most 6 L²||w||_2. Therefore

    ||T_H Z_w|| <=12 epsilon_21 L²||w||_2.

For Lambda=(L/m)^4, D_W(T_H Z_w)<=Lambda ||T_H Z_w||².
The ratio of its square-root energy to the lower bound in
CELL-ENERGY is O(sqrt(Lambda) beta L² epsilon_21), tending to
zero uniformly on the same diagonal, since
epsilon_21=O(L² eta') and L⁴ eta' tends exponentially to zero.
For sufficiently large k let the ratio be <=1/2. The stacked
conditional residual triangle inequality and L² contraction now
give, for Y_w=Z_w-T_H Z_w and beta in G_B,

    D_W(Y_w) >= 3/(4096 beta²)||w||_2²
             >= 3/(65536 c0) ||Y_w||².                 (CELL-SCORE-GAP)

The first inequality proves injectivity of w->Y_w, so the dimension
lower bound is real and belongs to the exact H-centered W complement.
It is not just a count of trial basis functions or a numeric
small-volume spectrum. The uniform constant concerns the same
normalized W block form and is independent of cutoff, volume and
profile. This generalizes the prior L time-profile result to a
fixed positive fraction of the full raw site count on the **same
isotropic good coupling windows**. On an actual continuum tuning
not lying in G_B the variance upper estimate remains unproved.
The arbitrary nonlinear curvature residual and cross-terms with
this score subspace remain open; a coercive restriction is not
an operator gap on the whole space. The probability derivation is
handwritten, and the accompanying exact controls validate geometry,
transfer identities and sampling arithmetic, not a formal measure
theorem or the physical mass gap.
