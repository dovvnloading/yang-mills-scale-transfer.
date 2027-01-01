# Joint raw repairs cannot uniformly erase moderate curvature at short widths

**Status:** handwritten analytic obstruction for the actual fresh Wilson
conditional law; not an obstruction to the full integrated split itself.
The point is to determine whether the narrow-sector joint charge can be
extended by assuming broad coarse roughness uniformly rare after a
polylogarithmic joint repair. It cannot.

## 1. Pin the actual exterior, not the coarse field

Use the repo's raw SU(2) action S = sum_p h(a_p), where
a_p=acos(Re P_p) in [0,pi] and h(t)=1-cos t. On an even torus N>=2m+8
choose a lifted tail cube C=[0,m-1]^4 (translate it away from the seam),
m>=4. The update set consists of **all four raw links with each tail in C**.
Let mu_C^eta be the conditional law given its unaugmented raw exterior
eta, as in the actual D_f of the joint-sector note. In particular no
coarse product inside C is frozen.

Let q=cos(theta)+i sin(theta), with
0<theta<=1/8 and (m+1)^2 theta<=pi/2. Use the commuting reference
Ubar_2(x)=q^(x_1), Ubar_1=Ubar_3=Ubar_4=1 on the lifted collar [-2,m+2]^4 containing every
plaquette that meets an updated link and every square below. Extend arbitrarily outside; only
the listed exterior values matter. On that collar the 12 plaquettes
have angle theta and all other plaquettes are identity. Fix eta to
Ubar's exterior values. This is allowed boundary data in the true
finite-volume Wilson law, with no gauge restriction on the interior
integration. It does not require the reference to be a globally
periodic constant-flux field.

For each transverse pair (x3,x4) in [0,m-1]^2, consider the planar
square [-1,m]^2 in directions 1,2 at that pair. It has
M=m+1 unit intervals per axis; all four perimeter paths use only
outside-tail links. Every 12 plaquette incident to an updated link is
among these squares, and any included unaffected plaquette is fixed.
Its addition to the local action changes it only by an exterior
constant. Every other affected plaquette has nonnegative energy and
zero reference energy. The fixed perimeter has product
q^(M^2); since M^2 theta<=pi/2 its angle is exactly M^2 theta,
not the unreduced angle of a winding product.

## 2. Exact minimum and stability under arbitrary noncommuting interiors

For every completion the outer boundary word is a product of conjugated
internal face words, once per unit face. This is the elementary
rectangle joining identity for group-valued lattice edges: for adjacent
rectangles, multiply the adjacent loop based at the common corner
(with the base path inserted as a conjugator), then the original
loop; the shared side and base path cancel. Apply it across each
row and then across rows. The bi-invariant sphere geodesic distance
a(g)=acos(Re g) obeys a(AB)<=a(A)+a(B), a(H g H^-1)=a(g) and
a(g^-1)=a(g). Thus for each square sum_p a_p>=M^2 theta.

A useful global supporting quadratic for 0<=t<=pi is

~~~
h(t) >= h(theta)+sin(theta)(t-theta)+(t-theta)^2/20.       (TANGENT)
~~~

For t<=1 use h''=cos>=1/2 throughout between the two arguments.
For t>=1, h(t)>=2t^2/pi^2>=t^2/5, sin(theta)<=theta<=1/8 and
theta sin(theta)-h(theta)>=0 (its derivative is theta cos(theta)>=0).
The slack is therefore >=(1/5-1/8)t^2>= (t-theta)^2/20.
Consequently the reference exactly minimizes the local action among
**all SU(2) completions**, because each square pays at least
M^2 h(theta), and the other affected planes have zero reference cost.
Equality forces every affected 12 face to have angle theta; no
restriction to Abelian completions was used.

Now replace the 2x2 tiles of the actual straight coarse 12 faces
whose vertices are inside C by their coarse boundary words (base
points of even parity in all four directions). Tiles are disjoint
as face sets, although adjacent perimeters may share edges. In each
selected transverse sheet, tile the square using intervals of length
two from the first eligible even coordinate through the last fully
interior tile, with length-one intervals for leftover strips. For the
rectangular cells other than chosen 2x2 tiles, expand them into their
unit faces. The same ordered joining identity gives the fixed outer
word as product of each coarse face and each remaining unit face,
up to individual conjugations; this is not a commuting-sum
approximation.

Write a_T for the angle of the coarse face of tile T, and
D_T=sum_(p in T)a_p-a_T>=0 by the joining identity on T.
Then on each sheet

~~~
sum_p a_p >= M^2 theta + sum_T D_T.
~~~

Summing (TANGENT) and adding the other affected planes gives the
stronger action deficit

~~~
S(U)-S(Ubar) >= sin(theta) sum_T D_T
                    + (1/20) sum_(included unit 12 faces p)(a_p-theta)^2.
                                                               (STABILITY)
~~~

Only changed action matters; all outside terms cancel. For each tile
with a_T<=2theta, either its four fine angles sum to >=3theta
(and D_T>=theta, giving sin(theta) theta>=theta^2/2), or their sum
is <3theta (sum of their squared deviations >=theta^2/4 by Cauchy).
For a_T>=6theta, its fine-angle sum is >=6theta, so squared
deviation sum >=theta^2. The two possible deficits use disjoint
tile face sets or terms of the nonnegative D_T sum, so for K(U)
equal to the count of all selected coarse tiles outside the
open interval (2theta,6theta),

~~~
S(U)-S(Ubar) >= theta^2 K(U)/80.                         (FLUX-COST)
~~~

In particular the minimum pins all coarse tile angles to 4theta
(the tangent equality also rules out cancellations). This rules out
the claim a full raw cube update automatically makes its interior calm
independently of the boundary flux even though coarse products are free.

## 3. True conditional probability, uniform in ambient volume

There are R=4m^4 updated raw links. In a chordal ball of radius
1/beta about each of their reference values, action changes by at
most 6R/beta by face incidence and unit quaternion isometry.
The product Haar mass of these balls is at least
(1/(100 beta^3))^R, for beta>=1 (the same cap bound as the
joint-sector note). Integrating this admissible product set gives
the lower conditional partition bound; use only the action
difference to Ubar, so no extensive ambient-volume factor enters.
For every integer k>=1,

~~~
mu_C^eta(K>=k) <= min(1, exp{R(6+log100+3log beta)
                              - beta theta^2 k/80}).          (FLUX-TAIL)
~~~

Take theta=beta^(-1/4)/20, the radius r used for the necessary
coarse-good premise in coarse-cap-obstruction. For sufficiently large
beta, a_T>2theta implies chordal |P_T-1|=2 sin(a_T/2)>theta,
whereas a_T<6theta implies the face is far from the central -1 cap.
With m=16 ceil((log beta)^6) (or any fixed multiple of that polylog
width), M^2 theta tends to zero and R log beta=o(sqrt(beta)).
Thus (FLUX-TAIL) at k=1 tends to zero exponentially in sqrt(beta):

~~~
mu_C^eta( every fully interior coarse 12 face has
           theta < |P_T-1| < 6theta ) -> 1.
~~~

The event is outside the all-minus-I conjunction already paid in
the previous note. These are **moderately rough, near-identity**
coarse plaquettes, not a narrow cap near -I, and every such face
violates the repaired-palindrome coarse-good necessary radius.
For larger m within M^2 theta<=pi/2, (FLUX-TAIL) with k a fixed
fraction of the number of tiles still bounds a positive density
of exceptions by a vanishing probability, since tile count is
of order m^4 and beta theta^2 >> log beta. This is a concrete
restriction on the scope of the proposed conditional repair
estimate, not a statement that typical unconditioned backgrounds
are pinned.

## 4. Positive mass and what this rules out

Let B_ext be the finite set of exterior raw links incident to
plaquettes meeting C. For another exterior eta' with sum of
chordal distances on B_ext to eta less than log(2)/(12 beta),
the two conditional action functions on the same updated
coordinates differ by at most six times this sum, up to their
irrelevant exterior-only constants. Ratio comparison of the two
normalized conditional densities gives a factor at most two
for the probability bound in (FLUX-TAIL). All measured tile
holonomies use only updated links (vertices strictly inside C
in the tail sense), so the event is unchanged by the exterior
perturbation. The exterior neighborhood has positive product
Haar measure and positive actual Wilson marginal probability
on each finite torus. Thus the essential supremum of the
conditional failure probability of a uniform calm-repair claim
tends to one, not merely its value on a zero-measure exterior.

This defeats a route to H-SPLIT that tries to make the broad
coarse-rough flag uniformly unlikely by doing a joint repair
at the old polylog widths and then reuse the coarse-good sweep.
It also defeats any finite stationary sweep confined to such
a cube with the same pinned exterior and claiming uniform
high-probability cleaning from every input; starting in its
conditional stationary distribution already contradicts that
claim. Simply permitting coarse products to change is not enough.
A viable proof must account for the exterior flux in the actual
coarse energy, or use larger joint regions in a way that charges
their energy to the physical normalized cube form. A repair
bound outside M^2 theta<=pi/2 is not contradicted by this proof.

This does not refute H-SPLIT on the true integrated law, show a
low global Rayleigh quotient, or prove a lower bound on the
conditional probability averaged over exteriors. The exterior
neighborhood can have very small total probability. In particular
the exponential physical widths in Corollary 102 are not in the
pinning regime. The precise next target is a joint conditional
estimate relative to allowable boundary flux (rather than
absolute coarse-goodness), with its exterior-information cost
controlled by D_c, or a volume-uniform alternative split on
the larger physical updates. None is established here.

Prior work: Bhattacharjee et al. v7 Proposition 468, Theorem 476
and Lemma 479 already exhibit constant-curvature critical fields
and a ceiling for particular chessboard/force arguments. Reuse
that motivation; the local, raw-exterior exact action minimization
and conditional heat-bath obstruction here are the scoped
contribution. Chatterjee, arXiv:2006.16229v5, Definition 2.3
illustrates the importance of the actual uniform exterior
quantifier; this note does not contradict his decay condition at
fixed coupling. No novelty or independent-review claim.

## 5. A positive replacement: large joint repairs can suppress *density*

The obstruction above suggests a different local premise rather than
a different threshold for the same impossible absolute-clean claim.
Here is a complementary sufficient width regime for **uniform
density** control on the fresh raw law, independent of exterior.
This does not assert a sharp transition radius.

For arbitrary exterior of a translated tail cube C with m>=8, there
are exactly 6 m^2(m-1)^2 completely updated plaquettes: for each
plane the base tail and both positive shifted tails must lie in C.
The set of affected plaquette bases in that plane is C together with
the two disjoint inward-facing base strips immediately outside C,
each of m^3 sites. Thus there are 6(m^4+2m^3) affected plaquettes
in total, of which 6(4m^3-m^2)<=24m^3 meet both updated and fixed
raw links. Resetting **all updated raw links to identity** gives
the unconditional action upper bound 48m^3 on the affected set
because the completely updated faces have zero energy. No
assumption relates the outside links to that reference.

Take the same r=beta^(-1/4)/20 and count J of completely interior
coarse 12 tiles with |P_T-1|>r. (One can include the other five
orientations using the same non-overlap of oriented fine faces.)
Each coarse face is a product of four conjugated fine faces; by the
chordal triangle inequality and Cauchy-Schwarz it requires total
fine action >=r^2/8 on its tile. Distinct coarse face tiles use
disjoint fine faces in the given orientation even when edges touch,
so S_affected>=J r^2/8. Using the Haar neighborhood about the
identity reset as in section 3 gives, now **uniformly over every
actual raw exterior xi**,

~~~
mu_C^xi(J>=j) <= min(1, exp{48 beta m^3
                      +4m^4(6+log100+3log beta)
                      -beta r^2 j/8}).                        (DENSITY)
~~~

The surface term is critical; omitting it would contradict the
flux-pinning construction above. Set m=2 ceil(beta^(3/4)/2),
and t_C equal to the number of fully interior coarse 12 tiles.
For any cube origin parity and m>=8, each of the four anchor
coordinates offers >=m/4 choices (the first two axes require room
for the length-two sides); hence t_C>=m^4/256. Take j=ceil(delta t_C)
and delta=beta^(-1/8). The negative term is at least
beta^(3/8)m^4/(819200), whereas the boundary term per m^4 is
O(beta^(1/4)) and the entropy term per m^4 is O(log beta).
In particular for sufficiently large beta (not a practical numeric
threshold), q_bad:=exp(-beta^(3/8)m^4/1638400) is a valid upper
probability for J>=j under every exterior.

This yields an actual local all-functions charge for a high-density
defect H_C={J>=j}: writing P_C for actual conditional expectation,

~~~
||1_HC f||² <= 2 ||f-P_C f||² + 2 q_bad ||f||².
~~~

It follows from (a+b)^2<=2a^2+2b^2 and conditioning the second
term. This is useful only when the defect weight and the
corresponding repair energy are matched. Summing these inequalities
without accounting for overlap produces q_bad times the number of
cubes; the inequality does **not** prove that a volume-independent
union of all local bad regions is negligible. For a local high-density
region it supplies the actual joint conditional input, while the
flux obstruction shows that a blanket requirement that every coarse
plaquette be good cannot be obtained by the old short repair.
The missing contribution is an all-L² complement argument that
charges sparse defects and residual boundary-flux information
rather than discarding them. This positive density estimate is only
for the original Wilson specification, not every pushed-forward
law, and does not by itself yield (H-SPLIT).

## 6. Full joint charge for a broad pervasive-density sector

There is one direct application of (DENSITY) to the actual
complement work, not just another tail probability. Fix beta large
enough for section 5, write b for its repair width m, and H_A
for the high-density event of that section in a translated
b-tail cube A. Let E_dense be the conjunction of H_A over **all
translated** b-cubes on the fine torus (or a predetermined family
with the containing-window property below). E_dense is
coarse-measurable: every witness is a count of straight length-two
coarse plaquette holonomies. Unlike the previous narrow central-cap
conjunction, there is no restriction of rough plaquette orientation,
angle beyond the threshold r, or central sign. It covers pervasively
dense rough sectors, not an arbitrary union of rough islands.

Use the actual fine and coarse conditional projections of
joint-frustrated-sector-charge, with widths M>=2n>=b,
N>=4(M+b+2), fine side N even, coarse side N/2. Each fine target
cube C contains floor(M/b)^4 disjoint b-tail cubes, using positions
spaced by b along each axis. For each such witness H_A the actual
fine exterior and all other selected witness indicators are
measurable in the raw off-A field. By iterating (DENSITY) in
this field (not assuming independence),

~~~
P_C 1_E_dense <= q_f := q_bad^(floor(M/b)^4).
~~~

For a coarse n-tail cube B, its raw lifted tail cube 2B has
side 2n. Every exterior coarse link's two straight raw tail
coordinates belong to the raw 2-cell of its own coarse tail, so
no exterior path uses any raw link with tail in 2B. We can pick
floor(2n/b)^4 disjoint b-repair cubes therein. The actual coarse
exterior is measurable off each, so the identical raw conditional
iteration, then conditioning down to the actual pushforward
exterior, gives

~~~
R_B 1_E_dense <= q_c := q_bad^(floor(2n/b)^4).
~~~

A predetermined subfamily is also allowed if each target fine
and lifted coarse cube contains at least one member (then use
q_bad or the number of disjoint included windows actually
guaranteed). The all-translates choice provides the explicit powers.

For a complement state, pick a violated H_A. Exterior compatibility
for E_dense can then hold only for a target cube touching the
support of that one witness. Its raw tails lie in A, and its
coarse tails lie in an interval box of width at most b/2+1.
The normalized number of compatible target placements is therefore
at most (1+b/M)^4<=16 on the fine side and
(1+(b/2+1)/n)^4<=81 on the coarse side. This geometric count
works across periodic seams and makes no independence assumption
about different violated windows. The two projection cross-term
estimates of joint-frustrated-sector-charge §§3–5 thus apply
without change, with these constants and q_f,q_c. All fine and
coarse cubes have an included witness. Writing Q for the actual
coarse projection, s=(2n/M)^4, the supported-subspace split is

~~~
D_f(1_E_dense f) >= (1-q_f)
  ( ||(I-Q)(1_E_dense f)||² + s D_c(Q(1_E_dense f)) ).
~~~

And two-sided gluing against arbitrary complement-supported tests
costs only O(sqrt(q_f)+sqrt(q_c)) with absolute constants (before
the same conditional coarse BP absorption), not the total number
of windows or target cubes. This expands the paid rough sector to
broad curvature values at fresh-Wilson physical widths large
enough to contain the repair. No extra F on that subspace is
needed. The conclusion is conditional as a full split on
E_dense^c, and this new conjunction cannot simply be made a
configuration-dependent cover of sparse islands: it is not
legitimate to count one violated witness for a union of events.
It may be used alongside the narrow conjunction only with
additional intersection/complement bookkeeping; this note does
not claim simultaneous coverage of all rough data or that those
two complements already have a split.
