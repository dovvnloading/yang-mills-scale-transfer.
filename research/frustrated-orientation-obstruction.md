# Rough-sector orientation obstruction at short growing cube widths

**Status:** handwritten analytic candidate for a genuine upper bound on the actual normalized conditional cube gap, not a kernel-formalized theorem or a mass-gap claim. It strengthens the [exact frustrated ground-energy result](frustrated-equilibrium-probe.md) (MIN) by studying near-equality, not a trial field or Monte Carlo. This gives a specific stop condition for a uniform all-width extension of the coarse-good repaired palindrome.

## 1. The ordered prism identity and equality geometry

Work in the same N-divisible-by-eight torus, fixed coarse products V*, normalized SU(2) action S. In a pinned even-even transverse 12 slice, for a 2x2 tile a consider the prism from transverse y to y+e3. Starting at any perimeter vertex, let B_1,...,B_8 be cyclic oriented bottom links, and A_i the corresponding upper oriented links transported to the bottom vertex frames by the vertical edges. Thus T=product B_i=-1, and A=product A_i is the upper perimeter holonomy brought to the starting bottom vertex. Put t=theta(A), d=pi-t. The lateral face angle is r_i=theta(D_i), where D_i=A_i B_i^(-1). With P_i=B_1...B_(i-1) and R_i=B_(i+1)...B_8 we have the two ordered identities

~~~
A T^(-1) = product_(i increasing) (P_i D_i P_i^(-1)),
T^(-1) A = product_(i increasing) (R_i^(-1) B_i^(-1) A_i R_i).
~~~

These telescope without assuming commutativity. Both products equal -A because T is central. The first factor of the first expansion is D_1; the final factor of the second expansion is B_8^(-1)A_8. The sum L of lateral angles is at least d by the bi-invariant triangle inequality. Let h(t)=1-cos(t) and define nonnegative wall slack

~~~
delta = sum_i h(r_i) - 8 h(d/8).
~~~

At the unique scalar minimizing parity profile of MIN, the upper mixed angle is alpha in (0,pi). Indeed the derivative of E in alpha equals (sin(alpha/4) - sin((pi-alpha)/8) + sin((alpha-gamma)/8))/8; at 0 strictly negative (for every gamma in [0,pi]), and at pi strictly positive. The exact ground energy is the minimum of the tile/prism functional and leaves no nonnegative slack.

When delta=0 and t=alpha, all r_i=d/8 and L=d<pi. The first ordered sequence gives a path on the unit sphere S^3 from identity to -A whose length equals their distance, so every factor lies along the common axis n=-Im A/sin t after transport to the base. In particular D_1 commutes with A. The second sequence gives the same axis statement for its last factor. When changing the base from the start of a bottom edge B_1 to the end, the new transported upper loop A_new equals A_1^(-1) A A_1. In the old bottom frame,

~~~
B_1 A_new B_1^(-1) = D_1^(-1) A D_1.
~~~

Thus upper-loop orientation is also transported by bottom edges at equality. For adjacent tiles choose a common shared corner so one tile has the common edge first and the neighboring tile has its reversed edge last. Then D_1 for tile one and B_8^(-1)A_8 for tile two are exact inverses at the same bottom frame. Their axes are opposite. Each tile's bottom anchor can be joined to the common corner by length-two coarse sides (at most four fine edges), so the corresponding transport in canonical coordinates is central. Define W_x at every coarse anchor x in the pinned slice by checkerboard sign (-1)^(x1/2+x2/2) times Im A based at x. At every minimizer W_x has norm sin alpha and agrees along all neighboring coarse anchors of that 12 slice. These vectors are covariant under coarse gauge, not standalone gauge-invariant scalars.

## 2. Quantitative near-equality, without an unspecified stability exponent

Let t range in a fixed closed interval I inside (0,pi) containing alpha in its interior; d=pi-t and a=d/8 then range in compact subintervals of (0,pi) and (0,pi/8). There is a uniform c>0 such that for every r in [0,pi],

~~~
h(r)-h(a)-sin(a)(r-a) >= c (r-a)^2.
~~~

For r<=pi/2 the tangent lies strictly below h except at a by convexity. On [pi/2,pi] the remainder is concave and positive at both endpoints: the tangent at pi is maximized over 0<a<=pi/8 at pi/8, where h(pi/8)+sin(pi/8)(7pi/8)<2 (for example h(pi/8)<=pi²/128, sin(pi/8)<=pi/8, pi²<10). The ratio by (r-a)^2 extends at r=a to cos(a)/2>0 and is positive by compactness. Summing gives

~~~
delta >= c sum_i (r_i-a)^2 + sin(a)(L-d).
~~~

For small enough delta, uniformly for t in I, each r_i stays in a compact subinterval of (0,pi/2), d-r_i>0 and L-r_i<pi. Write Q=-A=cos d + n sin d and D_1=cos r_1+v sin r_1, with both axes unit. The distance from D_1 to Q is at most L-r_1 by the ordered first product. Its cosine equals cos r_1 cos d+sin r_1 sin d v·n; by monotonicity and 1-Lipschitz cosine,

~~~
sin r_1 sin d (1-v·n) <= cos(d-r_1)-cos(L-r_1) <= L-d.
~~~

Hence |v-n|²<=C delta. The same argument applies to the last factor of the other ordered product, because distance from a product to its last factor is at most the sum of the other angles. In particular D_1 differs in chordal norm by O(sqrt(delta)) from cos r_1+n sin r_1, which commutes with A. The base-change conjugation identity in §1 then gives |B_1 A_new B_1^(-1)-A|²<=C delta. This estimate is cyclic-base-independent since delta and t are.

Apply the two first/last estimates at the shared corner to adjacent tiles with t,t' in I and small slack. Their factors are inverses, so their axes differ by a sign up to squared error O(delta+delta'). The oriented imaginary vectors have magnitudes sin t and sin t'; the magnitude difference squared is at most 2[(t-alpha)^2+(t'-alpha)^2]. Transport to anchors along at most four bottom edges per tile using the base-change bound and Cauchy-Schwarz. The net bottom transports are central at V*. Multiplication by the checkerboard signs gives

~~~
|W_x-W_z|² <= C [delta_x+delta_z+(t_x-alpha)^2+(t_z-alpha)^2]    (NEIGHBOR)
~~~

for neighboring coarse anchors z in direction 1 or 2. If either angle is outside I or either slack is not small, enlarge C: at least one of the four nonnegative terms is then bounded below by a fixed positive number, while |W_x-W_z|²<=4. Thus (NEIGHBOR) is a pointwise bound on every field, not just a neighborhood of the minimizer. All constants depend only on the fixed scalar optimum, not beta, N, or the number of cells.

## 3. Actual equilibrium bounds, no mixing or chart restriction

Let D=S-S_min. From the proof of MIN, all wall slacks sum to at most 2D (each shared lateral face counted twice), because the remaining tile/prism lower functional K is at least S_min. Also K is strongly convex in its angle variables: each on-site term 4h(t/4) has second derivative cos(t/4)/4>=1/8, all difference terms are convex. Its constrained minimum is the parity profile t*. Therefore K-S_min >= (1/16) sum_(a,y) |t_a(y)-t*_a(y)|², using the nonnegative first-order constrained optimality term. This holds even without stationarity of the original fine fields.

By the Haar cap and entropy argument of (STOP) in the preceding note,

~~~
E_mu D <= (45 M/beta)(6+log100+3log beta),    M=N^4/16.
~~~

Translations by even fine sites preserve V* up to a central anchor gauge: a shift of two in direction 1 flips V_2, corrected by (-1)^(coarse coordinate 2), periodic since N/2 even. All even transverse translations and direction-2 translations preserve V*. The law, angles, wall slacks and squared discrepancy are invariant under these transformations; there are M translates of each fixed pinned-to-mixed prism role. Consequently each individual delta has expectation at most 2 E D/M and each corresponding |t-alpha|² at most 16 E D/M. Thus (NEIGHBOR) yields

~~~
E|W_x-W_z|² <= C (1+log beta)/beta;      E|W_x|² -> sin² alpha
~~~

uniformly in N. At V*, common conjugation of all canonical free links preserves the law. Therefore for every unit imaginary vector u, the fixed-coordinate observable f=u·W_x has mean zero and variance (1/3)E|W_x|² >= sin² alpha/6 for all sufficiently large beta. This is an actual equilibrium second moment, independent of a heat-bath trajectory.

## 4. Actual cube upper bound and positive-mass invariant witness

For canonical fixed-V* cube updates, take side m>=2 and N>=4(m+8), N divisible by 8. The raw loop defining W_x is the vertical link from x to x+e3, the upper eight-edge perimeter, and the reverse vertical link. Its vertices lie within x+[0,2]^2×[0,1]×{0}; in canonical coordinates the vertical link is a tree link and the upper direction-1/2 edges have odd third parity, so none is a pivot. W is a fixed function of the free coordinates even when V varies. Gauge covariance is inherited by the rooted raw loop.

If a translated cube of side m misses this support (also allow a one-site boundary margin), the conditional energy of f is zero. At most (m+6)^4 cube origins can meet the support including this margin. For every such cube choose w=x+ell e1 where ell=2 ceil((m+6)/2), so the whole raw W_w support lies strictly outside, even through periodic seams (the assumption N>=4(m+8) prevents wrapping overlap). There are ell/2<=m+4 same-slice neighboring coarse steps from x. Using u·W_w as the canonical exterior predictor, path Cauchy-Schwarz gives

~~~
E[(u·W_x-u·W_w)^2] <= C (m+4)^2 (1+log beta)/beta.
~~~

Conditional variance minimizes squared error over exterior predictors. Dividing the summed contributions by m^4, the normalization incurs at most (1+6/m)^4, bounded for m>=2. Combining with the variance lower bound gives the actual fixed-sector normalized canonical Rayleigh upper bound C'(m+1)^2(1+log beta)/beta. Neither a single gauge-coordinate test at a point sector nor this augmented conditioning by itself establishes failure of the physical integrated F.

**Gauge-invariant physical test.** Near V*, let P(V) be the coarse 12 plaquette loop rooted at x and choose u(V)=Im P(V)/|Im P(V)| when noncentral. Set q(V,z)=u(V)·W_x(z); it is invariant under all fine gauge transformations because both factors are conjugated at x. For an intersecting physical cube, let H_(xw)(V) be the product of straight coarse links on the specified horizontal path from x to w (central at V*). The predictor

~~~
p(V,U_out)=u(V) · Ad_(H_(xw)(V)) W_w(U_out)
~~~

is measurable with respect to the **unaugmented** physical exterior together with all coarse V. W_w is the raw local loop outside the cube, not a canonical coordinate requiring a hidden transporter T. Even coarse links inside the cube are allowed here because the fibre form conditions on all V. This is not a predictor for the full physical Dirichlet form, which does not condition on all V.

For any V with sum of chordal displacements from V* over all coarse links less than r_beta=log2/(12 beta), the existing pivot Lipschitz argument gives density ratio upper/lower U/L<=2 on the common canonical free-variable product Haar space. In particular L>=1/2,U<=2. The coarse path has no repeated edges, and its product differs from its central V* value by at most r_beta by telescoping. Thus Ad_H W_w differs from W_w in norm by at most 2r_beta, since |W_w|<=1. At each such V and for its fixed unit u(V), the variance is at least half the V* directional variance (comparison of the minimum over constants), and the expected squared predictor error is at most 4 times the V* path error plus 8r_beta². The error expression in canonical coordinates is valid also for the raw physical predictor: both loops rooted at coarse anchors transform identically and their T dependence cancels. The same normalized bound follows for the true physical conditional-variance integrand.

To use the gauge-invariant integrated test, define O as the union of all coarse-gauge translates of this open ball; O is open, nonempty and invariant. Remove the locus Im P=0, which is product-Haar-null (condition on one coarse perimeter link) and preserved by gauge. The coarse marginal density is strictly positive, so the remaining invariant set has positive measure. The preceding per-sector comparison holds throughout this set by coarse gauge equivariance. Choose a nonzero gauge-invariant bounded bump supported there (an indicator suffices for L², or use a smooth compactly supported local bump averaged over the compact coarse gauge group). Multiply q by this bump. It is a single gauge-invariant test f on original fine configurations. Since the bump is coarse-measurable it multiplies both conditional variance and physical fibre-form integrands by its square. Integrate the pointwise quotient bound to obtain

~~~
Phi_m(f) / E_mu Var(f|V) <= C'' (m+1)^2 (1+log beta)/beta.   (OBSTRUCT)
~~~

The denominator is strictly positive; the rarity of the sector does not affect the ratio. No assumption on the probability of a global calm region is used.

## 5. Consequence and precise limits

For every sequence beta→infinity with m=o(sqrt(beta/(1+log beta))) and N divisible by 8, N>=4(m+8), (OBSTRUCT) tends to zero, ruling out a single beta-independent F constant in that width regime. This is not merely the canonical sufficient form: the physical original F of Bhattacharjee et al. Theorem 114 is obstructed on these parameters by an invariant test, because of the raw-exterior predictor.

For example take b=ceil((log beta)^6), m=16b and N any multiple of 8 >=4(m+8). These satisfy the repaired-palindrome width hypotheses for all sufficiently large beta, and m² log(beta)/beta→0; hence its *unrestricted* all-width extension without coarse goodness cannot be true. A fine heat bath alone cannot repair these rough coarse configurations. The condition n' >=2n and torus-size conditions in Theorem 114 permit such m,n (for example n=m/2 when m is even). However [Corollary 102, page 57](https://hexagonmath.org/pdf/2610.00341v7#page=57) fixes physical size ell=n_k a_k via n_k=2^k n0 and a_k=2^(-k)a0. In that tower the finermost width is dyadic-exponential in k; the present conclusion there would require n_k²(1+log beta_k)/beta_k→0, which has not been established and is not the physical weak-coupling scaling ordinarily sought. Failure of a small-width F does not imply larger-width failure: the available exterior predictor estimate loses m², is useless at exponential widths, and the actual split inequality need not require sector-uniform F if another joint coarse/fine energy is paid. No conclusion about the full tuned mass-gap problem, fixed-beta infinite-volume order, or global gauge symmetry breaking follows. The next substantive choice is long-distance orientation control on the actual widths or a joint split which charges rare-sector concentration to coarse updates.

## Prior-art and evidence

[Bhattacharjee et al. v7 Theorem 114, Remark 123](https://hexagonmath.org/pdf/2610.00341v7#page=62) provides the conditional integrated F/X/D split and leaves tuned weak-coupling inputs open. [Martinelli, Sinclair, Weitz, Sections 3.1–3.2](https://arxiv.org/pdf/math/0307336) use the standard block Rayleigh and point-to-set variance framework; neither application to the frustrated frozen Wilson law nor the near-equality geometry follows from that general method. The attached exact finite controls examine ordered noncommuting word cancellation, basepoint and shared-wall orientation, invariant raw predictors and periodic support. The analytic inequalities remain handwritten and must undergo independent mathematical and Lean formal review. No literature-priority claim.
