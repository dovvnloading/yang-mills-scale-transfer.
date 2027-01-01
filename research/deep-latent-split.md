# Deep actual joint energy: pay within-product fluctuations and isolate the latent defect

**Analytic candidate; no full joint or mass-gap closure.** Use the actual
straight-path tower of a single original SU(2) Wilson measure. The purpose
is to attack the collective discarded response rather than add another
field rarity bound. We prove a joint operator bound with a precise
posterior defect, and additionally bound the actual unaugmented physical
fibre energy for tests of bounded discarded-coordinate support, permitting
arbitrary dependence on all coarse variables.

## 1. Actual law and conditioning

At a stage with input paths of length b>=4 from the original raw lattice,
write U for the input stage links and V=c(U) for their straight length-two
products. Let W be the original raw coordinates off the interiors of all
length-b paths. By the published v7 Lemma 163 and Theorem 160, conditional
on W the entire U law is a product over input-stage links, with individual
densities within eta of Haar, eta=48(1+6 beta)^2 q_W^(b-4) as in
deep-exterior-information. W is **not observable from U or V**; all
comparisons below condition additionally and then average over the same
original Wilson law.

For any U-measurable L2 f define

    g=E[f|V],   h=E[f|W,V],   ell=h-g.

Orthogonality gives ||f-g||²=||f-h||²+||ell||². These norms are on the
original joint probability space (the marginal gives the same norms for
U-measurable functions). The functions h and ell need not be U-measurable.

At a fine-stage tail cube C of side m=2n, F_C denotes the actual raw-stage
exterior and G_B the V exterior of a coarse n-tail cube. Define actual
D_f and D_c as in joint-frustrated-sector-charge, with s=1.
Let D_c^W(H) be the averaged coarse normalized cube form with additional
conditioning W, defined on functions H(W,V). Let Phi(f) be the
unaugmented fixed-V normalized physical fibre form, conditioning on
V and F_C (not on W). The tower of conditional expectations yields

    D_f(f) >= m^(-4) sum_C E Var(f|W,F_C),
    Phi(f) >= m^(-4) sum_C E Var(f|W,V,F_C).

These are lower inequalities, not identifications of the actual heat
bath with a W-conditioned auxiliary heat bath.

## 2. Product cell comparison without a global density factor

Partition input-stage tails into 2^4 cells at even anchors. Include all
four positive links at each tail, even if their head exits the cell. Each
next-stage positive link's two factors have tails in its owning cell.
Thus conditional on W, the cell vectors are independent with possibly
nonidentical laws and c acts separately on each cell. Given W,V the
conditional cell laws are also independent. No global approximation of
the density by Haar is used for this part.

For a coarse cell rectangle B of side lengths r_i<=n, let P_B^W be
conditional expectation given W and fine cell vectors outside B, and
R_B^W the corresponding projection on V. The projection Q^W onto W,V
commutes with P_B^W: conditional on W, both are products of coordinate
projections, one integrates whole chosen cells, the other averages
each fine cell at its fixed coarse products. On W,V functions the
restriction of P_B^W is R_B^W. Hence exactly

    ||(I-P_B^W)f||²
      = ||(I-P_B^W)(f-h)||² + ||(I-R_B^W)h||².

To normalize, recall the orthogonal product decomposition by nonempty
sets of active cells (centered in each active coordinate, constant in
all others). On a component with active set A, the normalized translated
rectangle variance form multiplies its squared norm by
# {B:B intersects A}/product_i r_i. This coefficient is >=1 and is
nonincreasing in every side length. To see monotonicity in one direction,
fix the other coordinates of the translated rectangle. The permitted
origins in that direction form a union of circular intervals of length r
ending at selected projected A sites. If the cyclic gaps of these sites
are d_l, the count is sum_l min(r,d_l), which after division by r
is nonincreasing. Empty slices contribute zero. Average over the
remaining coordinates and repeat in each direction. This standard
product-projection argument also holds conditionally on W,V.

For each fine cube origin phase alpha in {0,1}^4, the complete fine
2-cells contained in it form a coarse rectangle with r_i=n-alpha_i.
Their first anchor is coordinatewise ceil(origin/2); as the origin
runs over its phase this anchor runs bijectively over coarse sites.
Conditioning additionally on all *other* fine links in C can only
decrease conditional variance. Thus the contribution of the complete
cells lower-bounds that of the right-hand side in section 1. In each
phase the normalized weight relative to the coarse rectangular form
is product_i r_i divided by (2n)^4. Summing phases gives exactly

    gamma_m = ((2n-1)/(2n))^4 = (1-1/m)^4.

Monotonicity of the normalized product form compares all such
rectangles from below to the n-cube form. The fibre-centered term
f-h has conditional mean zero given W (and W,V). Therefore, **for every
f in L2 of the actual stage law**,

    D_f(f) >= gamma_m [ ||f-h||² + D_c^W(h) ],          (PRODUCT-JOINT)
    Phi(f) >= gamma_m ||f-h||².                        (PRODUCT-FIBRE)

These are lower bounds on actual energies, using the true underlying
product representation and complete-cell containment. In particular,
the full variance within W,V fibres is paid with a uniform near-unit
constant, and the coarse component is paid simultaneously. No
collective D estimate or global conditional F was used. The cost of
discarding partial cells, sum_j(1-gamma_(2^j n0)), is finite under the
physical width tuning. The Haar-refinement result of v7 Theorem 110
is prior art; the calculation here applies to non-Haar independent
cells in the actual latent representation.

## 3. Actual coarse energy and a joint inequality with a local latent defect

Set eta<=1/8. Given W, V links are independent convolutions of two
input link densities, so each is within eta² of Haar. Given W and
V outside B, the V_B law is a product with those same coordinate
bounds. Given only V outside B, its law is a posterior mixture of
these products. Sequential conditional densities of both laws are
still within eta² of Haar. Use the conditional chi-square calculation
in deep-exterior-information section 2: the loss is bounded by

    L_0 = (1 + 4 eta^4/(1-eta²))^(4n^4) - 1.

For any coarse g and B, variance decomposition conditioning further
on W and the conditional chi-square bound on the posterior mean of
the centered test yield

    D_c^W(g) >= (1-L_0) D_c(g).

(This bound is useful when L_0<1.) This is an operator comparison
with no ambient-volume factor. Using h=g+ell and the elementary
Hilbert-space Young inequality for each projection difference, for
0<t<1 we have

    D_c^W(h) >= (1-t)D_c^W(g) - t^(-1)D_c^W(ell).

Consequently PRODUCT-JOINT becomes the following estimate on
the **actual** joint form for arbitrary U-measurable f:

    D_f(f) >= gamma_m ||f-g||²
            + gamma_m (1-t)(1-L_0) D_c(g)
            - gamma_m [||ell||² + t^(-1)D_c^W(ell)]. (LATENT-SPLIT)

No coefficient multiplies the total torus volume. The remaining
defect is a variance and the *local normalized coarse energy* of
the posterior discrepancy, not Lambda_c times its global variance.
If ell=0, one obtains the full near-unit joint split on that
subspace (take t down to zero). For general f the displayed
inequality does not assert the defect is small. Proving a
volume-independent absorption of this actual posterior defect
against joint dissipation is still required; one cannot simply
drop it. The discarded-label counterexample in deep-exterior-
information shows why near-Haar mixing by itself cannot give
that absorption, even when coarse BP is exactly Haar.

## 4. Actual fixed-V fibre bound on bounded discarded support

There is a nontrivial class of arbitrary L2 tests for which we
can absorb the variance component of the defect directly. Divide
fine-stage link variables into the two-link next-stage paths and
singletons consisting of each fine-stage link on no next-stage
path. For a path, its coarse product V fixes a conditional group
coordinate: choose its first link u, second link u^-1 V. For
singleton groups take their link directly. Given W,V, these
discarded group coordinates are independent.

Let f depend arbitrarily on ALL coarse products V and in addition
on no more than s such discarded group coordinates. The chosen
set may be a measurable function of V with deterministic size
bound s; conditional on V it is fixed. For paired groups, given
W,V, the density of u relative to Haar is

    p_1(u) p_2(u^-1 V)/p_V(V).

The denominator is within eta² of one by convolution. The ratio
is in [(1-eta)^2/(1+eta²),(1+eta)^2/(1-eta²)], hence in
[1-3eta,1+3eta] for eta<=1/8. The singleton density is closer
still. Given V alone, the conditional joint distribution of the
selected s group coordinates is a posterior mixture of product
laws with these bounds. Every sequential conditional density
given V and previous groups remains in the same interval.
Given W,V, each sequential conditional has the same bounds.

Applying the sequential chi-square estimate to the selected
groups, between their densities given W,V and given V, gives

    L_s <= (1+36 eta²/(1-3eta))^s - 1
        <= exp(58 s eta²)-1.

Conditional Cauchy-Schwarz to f-g, whose mean given V is zero,
now proves

    ||ell||² <= min(1,L_s) ||f-g||².

Combining with PRODUCT-FIBRE, without any latent conditioning on
the left, gives the **actual unaugmented fixed-V estimate**

    Phi(f) >= gamma_m (1-L_s) E Var(f|V).              (LOCAL-F)

In particular for any fixed n0 and for the deep tuning from
deep-exterior-information (b>=A k², beta=O(k)), s=O(m^4)
makes s eta²=O(k^-4) under its bound
eta<=(2^k n0)^(-2) k^(-2). This includes tests whose dependence
on discarded variables fits a fixed number of physical cubes,
even with unlimited nonlocal dependence on V. The loss
1-gamma_m and the resulting L_s are summable over deep
transitions. It is **not** uniform F on all L2: an extensive
discarded statistic may use s of order L^4. No coarse energy
comparison for arbitrary such tests follows from LOCAL-F
alone because D_c^W(ell) in LATENT-SPLIT remains.

This is an actual-law energy estimate, not just the conditional
probability of good fields. It removes the within-product mode
from the deep collective work, and provides a rigorous support
regime for F, but does not solve the latent global problem.
The next key obstacle is an all-support absorption for the
actual W posterior energy discrepancy (including sparse and
rough exteriors at shallow levels), not more tests of local
smoothing.

Prior art: v7 Proposition 109 and Theorem 110 already give
the Haar-refinement split; Lemma 163 and Theorem 164 supply
the mixture of product laws and mixed posterior score
covariances. We use that representation rather than claim it.
The conditional chi-square contraction is the known mechanism
described by Polyanskiy–Wu arXiv:1508.06025. The contribution
here is the physical-cell normalization and explicit
actual-law latent-defect estimate, with the genuine
localized discarded-support F bound. No claim of novelty
priority, independent review or kernel-formalized measure
theory is made.
