# Actual scalar curvature-score relaxation on weak-coupling windows

**Analytic candidate on a genuine subspace of the W residual**, not
the full W gap. A positive constant below is independent of cutoff,
volume and the signed time profile. The coupling may be chosen from a
positive-measure part of each relative weak-coupling window. A
prescribed physical tuning is not shown to intersect these good sets.

## 1. Obtain the actual extensive energy susceptibility on a window

Use the aligned diagonal L,b,K,n,m, beta<=C(k+1) as before. Let N=L^4,
D_p=1-Re P_p (normalized trace) and S=sum_p D_p, with deficit partition
Z_L(beta). Reuse the partition sandwich of
[weak-variance-window, section 2](https://github.com/dovvnloading/yang-mills-scale-transfer./blob/47b65dbd3449f849f7fc4a72b75d325327ae3eb8/research/weak-variance-window.md).
Its axial tree and open plaquette integration apply to arbitrary L>=2,
not just dyadic L; we do not use its dyadic chessboard step. With
z(s)=Haar integral of exp(-s D), there are 3N+1 periodic non-tree links
and 3N-4L^3+1 open pivots. The bounds are

    z(24 beta)^(3N+1) <= Z_L(beta) <= z(beta)^(3N-4L^3+1),
    z(beta/2) <= 48 beta^(-3/2),
    z(24 beta) >= beta^(-3/2)/8000                 (beta>=1).

Thus for beta>=1 and L>=log beta,

    log Z_L(beta/2)-log Z_L(beta) <= c0 N,
    c0 = 3 log 48 + 4 log 8000 + 6.

The surface correction is 6 L^3 log beta and is included in c0 N.
Since d log Z/d beta=-E_beta S, d² log Z/d beta²=Var_beta S
and E_beta S decreases with beta, it follows that

    E_beta S <= 2 c0 N/beta.

This is an actual bound on the expectation, not a bound on the
second derivative at a particular beta. For B>=1 with L>=log(2B),
integrate the second derivative:

    integral_B^(2B) Var_beta S d beta
       = E_B S - E_(2B) S <= 2 c0 N/B.

Therefore the subset G_B of [B,2B] on which
Var_beta S <= 4 c0 N/B² has Lebesgue measure at least B/2. For beta in
G_B,

    Var_beta S <= 16 c0 N/beta².                   (SUSCEPTIBILITY)

Take B_k=C(k+1)/2 for sufficiently large k, or any positive growing
linear B_k with 2B_k<=C(k+1). All beta in these windows have the
previous path-smoothing estimates with the same choice of b. This
does not choose a physical theory or follow from log Z that the
pointwise estimate holds for every beta. A narrowing window of
fixed additive width would give a different, generally inadequate
bound. The estimate selects a substantial subset of a **relative**
window, and the given physical beta_k might miss all these sets.

## 2. The positive transfer turns susceptibility into a whole profile bound

At integer time t write S_sp(t) for spatial plaquette deficits in
that slice and S_tm(t) for temporal plaquette deficits between t and
t+1. Use the symmetric step score

    s_t = S_tm(t) + (S_sp(t)+S_sp(t+1))/2,
    S = sum_(t mod L) s_t.

For any real profile w=(w_t) on the periodic time axis, define
F_w=sum_t w_t(s_t-E s_t). We need a bound for all profiles simultaneously,
including sign-changing and global Fourier modes, not just S.

Here use the finite periodic *pure gauge* transfer operator, as in
[Luscher, DESY 76/54, sections IIB-IIC](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf).
The following specifies the matrix and insertion to avoid importing
an infinite-volume or physical-Hamiltonian gap. On spatial links
let M_beta multiply by exp(-beta S_sp/2). Let C_beta be the product
convolution with the class kernel k_beta(U)=exp(-beta(1-Re U)).
It is positive: e^(beta Re U) expands into a positive sum of powers
of the fundamental character divided by two, whose tensor product
decompositions have nonnegative multiplicities. Hence each
convolution Fourier multiplier is nonnegative. The group integration
over all temporal links in a single step is the orthogonal spatial
gauge projection P_g; C_beta commutes with P_g by class invariance,
and M_beta commutes with P_g by gauge invariance. Consequently

    T_beta=M_beta C_beta P_g M_beta >=0.

In kernels, T_beta(x,y) integrates the temporal links of the step
between spatial configurations x and y with weight exp(-beta s_t).
The product of L such kernels integrates exactly the periodic
Wilson action with normalized Haar, so Z_L=Tr(T_beta^L). In particular
the temporal holonomy has not been set to identity on the periodic
seam. The kernels and their beta derivatives are smooth on compact
finite products; the operators are Hilbert-Schmidt. Products of at
least two such bounded kernels are trace class, and the cyclic
integrals coincide with their trace. All uses below have L>=4.

A_beta=-d T_beta/d beta is selfadjoint; its kernel inserts s_t.
Set J=A_beta-(E s_t)T_beta. For j=1,...,L-1, the two scores live
in two different step factors, even at adjacent steps or across
the seam. Direct differentiation/insertion in the product gives

    C(j) = Cov(s_0,s_j)
         = Tr(J T_beta^(j-1) J T_beta^(L-j-1))/Z_L >=0.

The last trace is a Hilbert-Schmidt squared norm, since T_beta is
positive and J is selfadjoint. At j=0 the classical variance C(0)
is nonnegative. We do not identify C(0) with two insertions in the
same step. Translation invariance now gives row sum
sum_j C(j)=Var_beta(S)/L. For arbitrary real w use
2 w_u w_v <= w_u²+w_v² termwise with these nonnegative covariances.
On G_B this gives

    Var_beta(F_w) <= (Var_beta(S)/L) sum_t w_t²
                  <= 16 c0 L³/beta² sum_t w_t².    (PROFILE)

This controls every temporal wave simultaneously. If the step
score used only the earlier slice's full spatial action, its kernel
insertion would not in general be selfadjoint; the squared-norm
argument cannot be made with that asymmetric score. If the transfer
has negative eigenvalues, the same claimed inequality on distinct
steps is not valid.

## 3. Actual W curvature dissipation, independent of the profile

Let Z_w=E_mu[F_w|W] (centered). This is a W scalar energy score;
on the marginal it is the directional score for the time-dependent
coupling perturbation specified by w, up to sign. Jensen and PROFILE
give its variance upper bound. We prove a lower bound on its actual
normalized W cube energy, not a Gaussian fluctuation approximation.

Select temporal links e=(t,x,0) with all three spatial coordinates
x_i even and x_i mod b in {2,4,...,b-2}. There are
(L/b)^3(b/2-1)^3 >= L³/64 such links at each t for b>=4 even.
They share no plaquette with each other: parallel temporal links
in a plaquette have transverse displacement one and the same time
tail, whereas our spatial coordinates are even. No selected link
shares a plaquette with any deleted I link. Indeed a temporal
neighbor in an incident plaquette still has at least two spatial
coordinates not divisible by b, excluding its original coarse
line. A spatial link in that plaquette has at least two other
spatial coordinates not divisible by b, excluding its own coarse
line as well. This includes periodic seams; the coordinate checks
below use precisely the actual I geometry. In particular S (the
action) and this selected link set should not be confused.

For any aligned W cube A_y, fix all W links other than the selected
ones in A_y. In the actual raw conditional law their link variables
are independent one-link spherical tilts, given also the I variables;
their laws are functions only of the fixed W links because no selected
link shares a plaquette with I. Conditioning down therefore gives
the same product law in zeta. All other contributions to Z_w are fixed
under this conditioning: when a plaquette contains an I link its
conditional mean given W depends on the six staples of that I link,
none containing a selected link. For a selected temporal link with
tail time t, all six incident plaquette deficits enter F_w with
the **same coefficient w_t**, regardless of signs of w elsewhere.
The spatial half-slice terms do not contain a temporal link. Thus
the dependence of Z_w on the selected links is an additive sum,
with the term for e equal to -w_t v_e dot U_e plus a constant,
where v_e is the six-staple quaternion vector.

Use the actual one-link covariance lower bound of
[conditional-variance, sections 1-2](https://github.com/dovvnloading/yang-mills-scale-transfer./blob/47b65dbd3449f849f7fc4a72b75d325327ae3eb8/research/conditional-variance.md),

    Var(v_e dot U_e | all other links)
            >= |v_e|²/[2^24(1+6 beta)²].

For sufficiently large beta on our diagonal, cubic symmetry and
the energy expectation bound from section 1 give
E Re P_p >=1-c0/(3 beta)>=1/2 for every plaquette. Since
v_e dot U_e=sum_(p incident e) Re P_p and |U_e|=1,
E |v_e| >=3, hence E |v_e|² >=9. No pointwise lower bound on
staple alignment is assumed, and no rare-sector cut is made.

By conditional-variance monotonicity the actual W cube heat bath
has energy at least the sum of these selected-link conditional
variances. Each selected link's tail belongs to exactly n^4 aligned
cubes; the n^-4 normalization cancels that count, even for periodic
time profiles. The pointwise elementary covariance estimate would give
d0=9/(64*49*2^24). We can do considerably better asymptotically by
reusing section 3 of the same one-link note, without assuming that
all staples align. It establishes kappa² Var(R) -> 3/2 for the
longitudinal coordinate R=1-U_0 at large kappa. Here
beta² Var(v_e dot U_e | exterior)=kappa² Var(R), where
kappa=beta|v_e|. Since 6-E|v_e| <= 6 E D_p <= 2c0/beta,
Markov gives P(|v_e|<3)<=2c0/(3 beta). On |v_e|>=3 the preceding
longitudinal bound is eventually >=1, uniformly in the exterior
on that event. Averaging (without discarding the other nonnegative
conditional variance) gives at least 1/(2 beta²) for sufficiently
large beta. Thus for every w,

    D_W(Z_w) >= d0 L³/beta² sum_t w_t²,
    d0=1/128.                                   (CURVATURE-ENERGY)

This lower bound holds for every sufficiently large beta with
L>=log beta, not merely the good subset. It is the variance upper
bound that uses the susceptibility window. Combining the two gives
D_W(Z_w)>=d0/(16 c0) ||Z_w||² on G_B uniformly in w. The
coefficient is conservative, but positive.

## 4. Move the entire score sector into the actual dense-centered residual

Write T_H for conditional expectation onto the dense retained
W-path products of [off-path-dense-transport](off-path-dense-transport.md)
(not the physical transfer operator T_beta). For each raw
plaquette p the centered W projection f_p=E[D_p-E D_p|W] is
bounded in absolute magnitude by 2 and supported in W on at most
21 raw links: if p contains an I link, integrate it against its
six three-link staples; otherwise use the four original links.
Thus it reads at most 21 links per retained path, independently
of volume. Applying CURVATURE from the dense note yields

    ||T_H f_p|| <= 2 epsilon_21,
    epsilon_21² <= (1+4 eta'²/(1-eta'))^M-1,
    eta'=max(eta,48(1+6 beta)^2 q_W^(b-23)).

Every temporally weighted score Z_w is a sum of these centered
f_p, with coefficients w_t on temporal plaquettes and
(w_t+w_(t-1))/2 on spatial plaquettes. Their absolute sum is
<=6 L³ sum_t |w_t| <=6 L^(7/2)||w||_2. Consequently

    ||T_H Z_w|| <= 12 epsilon_21 L^(7/2)||w||_2,
    D_W(T_H Z_w) <= Lambda ||T_H Z_w||²,
    Lambda=(L/m)^4.

The seminorm sqrt(D_W) is the norm of the stacked conditional
residuals. Relative to the lower bound CURVATURE-ENERGY, the
ratio sqrt(D_W(T_H Z_w))/sqrt(D_W(Z_w)) is at most

    12/sqrt(d0) * sqrt(Lambda) beta L² epsilon_21.

This tends to zero on the same diagonal: M<=4L⁴, eta' is
bounded by a constant multiple of the earlier eta for large
beta, epsilon_21=O(L² eta'), and the strict margin in A yields
L⁴ eta' exponentially small, beating the polynomial factor.
This uses the volume count for the **dense** products, not the
much smaller original coarse family. For all sufficiently large
k, the ratio is at most 1/2 uniformly in w and beta in the window.

Let Y_w=Z_w-T_H Z_w. This is in the curvature-bearing H-centered
W complement. By the seminorm triangle inequality and the
projection contraction for the norm, at every beta in G_B,

    D_W(Y_w) >= (d0/4) L³/beta² sum_t w_t²
             >= d0/(64 c0) ||Y_w||².             (SCORE-GAP)

The first lower bound also proves that the map from all real
L-dimensional time profiles to Y_w is injective. This is an
actual uniform lower bound on a growing-dimensional subspace
inside the previously unbounded complement, not merely exclusion
of another smoothed transport mode. However it says nothing about
cross terms with arbitrary other curvature residual tests, nonlinear
functions of those scores, or uniform gap at a fixed prescribed
beta_k. Even on the selected windows it is **not** the whole W gap.
The current objective remains the uniform W bound on all
gauge-invariant H-centered L2 tests; compatible continuum tuning,
formalization, and independent review are also open.
