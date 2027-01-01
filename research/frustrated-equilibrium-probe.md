# Exact ground energy and scalar staggered-order stop test at the frustrated coarse sector

**Status:** handwritten analytic result for the actual unrestricted fixed-coarse SU(2) Wilson fibre, with exact finite geometry and rational certificates and separate floating-point heat-bath diagnostics. Not a kernel-formalized theorem, a proof/refutation of full F, or the physical mass gap. This targets the scalar test in [spectral-certificate-interface](spectral-certificate-interface.md). Earlier trial states were not ground states.

## 1. Exact variational minimum, without restricting the lower bound to commuting fields

Take N divisible by eight and fix precisely V* of [frustrated-center-sector](frustrated-center-sector.md). Write h(t)=1-cos(t), and theta(g)=arccos(Re g) in [0,pi] for bi-invariant spherical distance from g to 1 in SU(2). Products obey the triangle inequality in this distance.

For each disjoint 2x2 tile a in the 12 plane at each transverse site y=(x3,x4), let T_a(y) be its ordered perimeter holonomy (eight edges) and t_a(y)=theta(T_a(y)). At even-even transverse sites T_a(y)=-1 by the coarse constraint.

**Angle-energy lemma.** If k>=2, angles s_i in [0,pi] have sum >=u with 0<=u<=pi, then sum h(s_i)>=k h(u/k). First decrease angles to attain sum u, using monotonicity of h. Averaging any two with sum <=pi does not increase cost by the identity cos(s)+cos(t)=2cos((s+t)/2)cos((s-t)/2). Repeated max/min averaging converges to equal angles. For each tile the four fine plaquette holonomies, transported along interior paths to the perimeter base point, multiply in an order giving T_a(y). Their angles sum to at least t_a(y), and their energy is at least 4h(t_a(y)/4).

For a positive transverse edge y→y+e_d, d=3,4, transport the eight upper perimeter edges to bottom vertex frames using transverse links. In cyclic order these multiply to the upper perimeter holonomy conjugated by the transverse base link. Each transported upper edge differs from its corresponding bottom edge by a conjugate of the corresponding lateral plaquette or inverse. Bi-invariant product triangle inequality then gives |t_a(y)-t_a(y+e_d)| <= sum of the eight lateral plaquette angles. This works for arbitrary noncommuting fields, not cancellation of unordered plaquettes. Each lateral face on a tile boundary occurs exactly twice across adjacent tile perimeters, including seams. Other mixed faces and 34 faces have nonnegative energy. Therefore on the entire fibre,

~~~
S(U) >= sum_a [sum_y 4h(t_a(y)/4)
             + sum_(y,d=3,4) 4h((t_a(y)-t_a(y+e_d))/8)].
~~~

These functions are convex on the respective ranges [0,pi/4], [-pi/8,pi/8]. Average each t_a over translations by two on the transverse torus by Jensen, with edge differences kept together. The four parity values have even-even value pi. Exchange transverse directions and average again: mixed values become equal, alpha, and odd-odd value gamma. Each of four unordered parity adjacency pairs occurs N²/2 times among positive transverse edges; each parity site occurs N²/4 times. There are N²/4 tiles a. Dividing by N⁴ gives

~~~
S(U)/N^4 >= min_(0<=alpha,gamma<=pi) E(alpha,gamma),
E(alpha,gamma) = [h(pi/4)+2h(alpha/4)+h(gamma/4)]/4
                 + h((pi-alpha)/8) + h((alpha-gamma)/8).       (G)
~~~

### Saturation by an admissible lift

Let t(y) take values pi, alpha, alpha, gamma by transverse parity. For any fixed unit imaginary quaternion k take raw commuting U_d(x)=exp(k A_d(x)) with

~~~
chi(x)=(-1)^(floor(x1/2)+floor(x2/2)),
A_1(x)= chi(x)t(y)/8 if x2 even, else 0,
A_2(x)=-chi(x)t(y)/8 if x1 even, else 0,
A_3(x)=A_4(x)=0.
~~~

Each elementary 12 plaquette in tile a has signed phase chi(a)t(y)/4; every lateral boundary face has phase of magnitude |t(y)-t(y+e_d)|/8. All other mixed and 34 plaquettes are identity. Hence all energy inequalities are attained. Straight length-two coarse edges have phases ±pi/4 with checkerboard signs; coarse 12 products are exp(k chi pi)=-1. All other coarse plaquettes are identity. Each fundamental coarse cycle has identity holonomy since signs alternate along directions 1 and 2 (N/2 even), and phases in directions 3 and 4 vanish. The prescribed central V* has the same plaquettes and fundamental cycles. The ratio of these commuting coarse link fields is a flat torus connection with trivial fundamental cycles. Integrating the ratio along paths yields a well-defined periodic gauge at anchors transforming the coarse field to V*. Extend this anchor gauge along canonical trees to make each tree link 1. Pivots are then exactly V*, with action unchanged. This constructs an admissible lift for every alpha,gamma, including endpoints, proving

~~~
S_min(V*,N) = N^4 min_(0<=alpha,gamma<=pi) E(alpha,gamma).         (MIN)
~~~

No assertion that every minimizing field commutes is necessary. Compactness gives an optimizer; strict convexity of the on-site terms in (G) gives a unique pair of minimizing angles. Numerical two-dimensional minimization suggests alpha/pi≈0.28444, gamma/pi≈0.14233, E≈0.12798673; these are not certified extrema. A rational ground-energy bracket does not use these decimals: h(u)/u² is decreasing on [0,pi/4] by the monotonicity of sin(u/2)/(u/2), and likewise on [0,pi/8]. Put a=alpha/pi, b=gamma/pi. Exact rational radical comparisons give

~~~
E >= A(1+2a²+b²)+B[(1−a)²+(a−b)²],
A=183/2500 < (1−cos(pi/4))/4, B=761/10000 < 1−cos(pi/8).
~~~

This positive definite quadratic has minimum 307917813/2424360625>127/1000. For the upper bound choose a=2/7,b=1/7, use h(u)<=u²/2, pi²<10 and (1−cos(pi/4))/4<74/1000; this gives E<=7269/56000<13/100. Thus 0.127 N⁴ < S_min < 0.130 N⁴. The earlier rational period-expanded trial density was approximately 0.25283, far above the true minimum.

## 2. Scalar trace rigidity and uniform weak-coupling stop test

In a pinned tile, fix any one fine plaquette angle t. The three other angles sum to at least pi-t. By the angle-energy lemma the total tile energy is at least h(t)+3h((pi-t)/3). Put u=pi/4. The supporting tangent to h at u bounds h below on [0,pi]: convexity handles [0,pi/2], and on [pi/2,pi] the difference from the tangent is concave and nonnegative at the endpoints. At pi the difference is positive because sqrt(2)+1>3pi/4 (use sqrt(2)>7/5, pi<22/7). On [0,pi/3] we also have h''>=1/2; Taylor's remainder gives

~~~
h(t)+3h((pi-t)/3) >= 4h(u)+(t-u)^2/12
                   >= 4h(u)+(cos(t)-cos(u))²/12.
~~~

The linear tangent terms cancel exactly. Apply this improved inequality to the fine even-anchor 12 face in each pinned tile; retain all other tile and prism inequalities and (G). Define M=N⁴/16, c=cos(pi/4), and F=F_stag of the spectral note. The M staggered signs sum to zero since N/2 is even. Cauchy-Schwarz now yields on every field in the actual fibre

~~~
S(U)-S_min >= (1/12) sum_(even x)(Re P_12(x)-c)^2
            >= F(U)^2/(12 M).                                  (RIGID)
~~~

Every global minimizer therefore has the same relevant trace c and F=0, irrespective of whether it is one of the displayed commuting fields.

For the actual finite conditional law let L=45M be the number of free links; take a product-Haar ball of chordal radius 1/beta, beta>=1, around a canonical minimizer furnished by (MIN). Each cap has mass >= beta^(-3)/100 by the existing Haar cap bound. Oscillation of S from the minimizer is at most 6L/beta because each link belongs to six plaquettes. Hence the normalized ground-shifted partition function obeys

~~~
Z' = integral exp(-beta [S-S_min]) dHaar >= exp(-6 L)(beta^(-3)/100)^L.
~~~

Nonnegative relative entropy of the Gibbs law with respect to product Haar gives beta E_mu(S-S_min) <= -log Z'. With (RIGID) this supplies the actual equilibrium inequality

~~~
E_(mu_V*)[(F/M)^2] <= min(1, 540(6+log(100)+3log(beta))/beta). (STOP)
~~~

The mean of F is exactly zero by coarse translation, though the bound does not require that fact. In particular sup_(N multiple of 8) E[(F/M)^2]→0 as beta→infinity. This rules out the specific beta-independent positive-amplitude scalar staggered-order hypothesis sought in the spectral note as beta grows, uniformly in volume. It does **not** rule out slow modes whose amplitudes shrink with beta, or nonzero order at an individual fixed beta. It does not bound the whole cube gap or refute/close F. A different orientation-sensitive test or joint split deserves priority.

## 3. Independent numerical diagnosis (not used in the proof)

The C++17 program updates all 45 free SU(2) coordinates per two-cell in the actual periodic frozen-coarse action; it does not restrict updates to the initial periodic ansatz. Each single-link density is exp(beta dot(s,u)) up to normalization, with s obtained from six oriented staples. For kappa=beta|s|>=1 sample t=1-u0 from Gamma(3/2, rate=kappa) and accept with sqrt(1-t/2) for 0<=t<=2, giving the analytic density proportional to sqrt(t(2-t))exp(-kappa t) in ideal real arithmetic. For kappa<1 use Haar rejection with exp(kappa(u0-1)). Independent sphere directions and rotation to staple mode complete the draw. Implementation is floating point and pseudorandom, not numerical exactness or verified mixing.

Reproduce by compiling with c++ -O3 -std=c++17 research/frustrated-equilibrium-probe.cpp -o /tmp/ym-probe. Run /tmp/ym-probe audit: compares axial first/second moments at kappa=0,0.5,1,5,32,128 with independent deterministic angular quadrature (100,000 draws, 200,000 quadrature points each, tolerance 0.008). All six passed. Every trajectory checks direct six-face action differences against 100 random staple perturbations before and after, all fixed and coarse products, and all unit norms. Starts plus/minus reproduce exact trial signs and density; center and independently Haar-random free coordinates are controls.

Arguments: N beta start seed sweeps stride. Seeds N*1000+beta*10+index (plus/minus/random/center indices 0/1/2/3, beta=0 random index 0). N=8 uses 800 sweeps, N=16 uses 400, beta=0 uses 100; record every 10 sweeps. CSV includes start values. All 26 trajectories finished, 1,486 rows. Tail is the last half of recorded points, not certified equilibration.

| N | beta | Tail action/N^4 range | Tail RMS normalized F range |
|---:|---:|---:|---:|
|8|8|0.66833–0.67005|0.01153–0.01402|
|16|8|0.66955–0.67248|0.00316–0.00360|
|8|32|0.26044–0.26101|0.00515–0.00617|
|16|32|0.26058–0.26583|0.00134–0.00227|
|8|128|0.16092–0.16103|0.00288–0.00328|
|16|128|0.16097–0.16606|0.00054–0.00119|

Opposite ordered starts begin at normalized F ≈±0.12107. Neither retains large amplitude in these trajectories. At beta=0, each even-anchor face is one distinct free edge up to inversion because the remaining three are tree links. Independent Haar traces give exact RMS 1/(2sqrt(M)), i.e. 0.03125 and 0.0078125; short random runs gave 0.03883 and 0.00491 (not a precision test). In N=16 beta=32 and beta=128 runs differences between starts persist in action; finite-sweep bias is evident. No thermodynamic scaling or equilibrium inference follows from the simulations. (STOP) is independent of this code.

## 4. Checks and next obligation

The separate standard-library Python checker verifies signed phases, all coarse products/gauge consistency including seam cycles, exact canonical tree and pivot values, wall multiplicities and rational action multiplicities on four full periodic volume/angle choices. Arithmetic is integer modulo 2pi in rational angle units, not floating-point dynamics; the irrational optimizer is unnecessary for this structural check. An invalid coarse period is rejected. It verifies radical and quadratic rational bounds in (G). These are finite construction and coefficient checks, not a Lean proof of the nonabelian inequality or probability argument.

Next analyze equality and near-equality conditions of MIN for orientation, transports and interface costs in the actual fibre, asking whether orientation correlations supply a low normalized Rayleigh quotient for valid tests. Global SU(2) rotation of a minimizing field is not itself gauge-invariant order; its equilibrium distribution or a cube bottleneck does not follow automatically. Alternatively a joint coarse-defect-weighted transfer may avoid strong all-sector F. F-COARSE stays open.

Prior-art boundary: [Bhattacharjee et al. v7, Theorem 114 and Remark 123](https://hexagonmath.org/pdf/2610.00341v7#page=68) gives the conditional split. [Theorem 476, Lemma 479 and Remark 482](https://hexagonmath.org/pdf/2610.00341v7#page=260) use constant-curvature critical configurations to show a limitation of defect detection; they do not establish this particular constrained variational identity. [Biskup, Sections 5.3 and 6.2](https://arxiv.org/pdf/math-ph/0610025) treats reflection-positive phase coexistence by chessboard estimates; no applicability of reflection positivity to frozen V* is assumed. We assert a concrete delta relative to this repository's unresolved target, not priority in the literature.
