# Deep effective-law exterior information: surface and interior losses

This is a handwritten candidate for one of the three actual split
inputs, not a full split. Use the original Wilson law with raw
coefficient beta (normalized real trace). At a stage whose links
are length-b products of original raw links, b>=4, the next map
concatenates pairs of those stage links. Work on the actual stage
law, never a fresh Wilson replacement.

## 1. Conditional product representation and touched-path laws

Use v7 Lemma 163, Theorem 160 and Remark 169: conditioned on W
(the original links off all length-b path interiors), the input
stage links are independent and have Haar densities in
[1-eta,1+eta], where the published conservative bound is

    eta = 48(1+6 beta)^2 (4 beta/(4 beta+1))^(b-4).

Indeed b-2 raw interior links per input path are integrated,
with both endpoints and off-path links in W. The Wilson
normalization beta_W in that theorem is our beta. We use the
published representation, not infer independence after averaging W.

Let C be a fine-stage tail cube of side m=2n, F its full
unaugmented exterior sigma field, and T the next-stage paths
touching its updated tails. Let G be the coarse variables
outside T, which are functions of F. A next-stage path contains
two fine-stage links. Separate T into I (both updated) and B
(exactly one updated). Paths are disjoint as sets of fine-stage
edges. In four dimensions |I|<=4m^4 and |B|<=8m^3: on each
longitudinal line only the two ends can straddle the interval,
and for each direction at most m^3 transverse lines meet C.
The torus side is even and at least 2m+4.

Given W and F, the untouched fine variables inside C are
conditionally independent with their original W-dependent laws.
The touched coarse products are therefore independent given
W,F, not given F alone. For a partly touched path the updated
link's density is translated by a known exterior factor,
so its distance in sup norm from Haar is <=eta. For a fully
touched path use Haar convolution: if p=1+a, q=1+c with
integrals of a,c zero and sup norms <=eta, the product density
is 1+a*c, with sup norm of a*c <=eta^2. This improves the
interior term without assuming any cross-path decorrelation
after integrating W.

Order T arbitrarily. Given F and the previous T products,
the next product has a conditional Haar density in
[1-d_i,1+d_i], d_i=eta^2 on I and eta on B. This follows by
conditioning on W and then mixing: previous products use other
paths and do not change this coordinate conditional on W,F.
The same bound holds given G and the previous T products by
the tower property. All these conditional statements are on
actual marginal laws. For eta<1 the densities are positive.

## 2. Sequential chi-square bound, rather than bulk density ratio

Fix an F value, hence its G value. Let p and q be the T
conditional densities given F and G, and p_i,q_i their
sequential conditional densities for each fixed preceding T
prefix. Since both are within d_i of one, normalization gives

    integral p_i^2/q_i dHaar
     = 1 + integral (p_i-q_i)^2/q_i dHaar
     <= 1 + 4 d_i^2/(1-d_i).

Multiplying sequential densities and integrating the last
coordinate first, repeatedly, bounds the entire conditional
chi-square by

    chi^2(p||q) <= L_C
     := (1+4 eta^4/(1-eta^2))^|I|
        (1+4 eta^2/(1-eta))^|B| - 1.

The order matters; there is no assumption of independence
in p or q. A naive ratio of bulk upper and lower densities
would instead lose the square of the number of touched paths.
Here, for eta<=1/2, set u=32m^4 eta^4+64m^3 eta^2.
Then L_C<=exp(u)-1, and <=2u when u<=1.
The surface term vanishes on origins with even alignment,
where no path is partly touched. In particular these constants
do not depend on the ambient torus.

For any real coarse function h with E[h|G]=0, conditional
Cauchy–Schwarz under q yields

    |E[h|F]|^2 <= L_C E[h^2|G].

Thus ||E[h|F]||^2 <= L_C ||h||^2. This is precisely the
individual X estimate of v7 Theorem 114 for the touched-path
exterior, with rho=sqrt(L_C). It is valid for arbitrary L2
coarse tests, not just bounded/local tests or typical labels.
Equivalently for coarse g,

    E Var(g|F) >= (1-L_C) E Var(g|G).

The upper comparison is the usual nested conditional variance
identity. Summing the lower comparison: for each fine origin x,
the coarse n-tail cube at coordinatewise ceil(x/2) is contained
in T (its first path links lie in C), and each coarse origin
has 16 fine origins. Nested projections and m=2n therefore give

    D_f(g composed with c) >= (1-L) D_c(g),

with L=exp(u)-1 uniform across origins. This is a coarse-only
energy estimate in the actual tower, not an inequality for f
with arbitrary discarded component f-Qf.

## 3. Tuned deep levels

In Corollary 102 notation let the original depth be k,
stage j=1,...,k with b=2^(k-j), m=2^j n0 and fixed n0>=2.
If beta<=C(1+k), the bound on eta is a polynomial in k times
exp(-(b-4)/(4 beta+1)). Choose a constant A depending on C
and n0 large enough that b>=A k^2 gives

    eta <= (2^k n0)^(-2) k^(-2)

for all large k. Then u=O(k^(-4)) uniformly in j (the terms
m^4 eta^4 and m^3 eta^2 are even smaller); the sum of L over
all such transitions is O(k^(-3)). Only O(log k) transitions
nearest the original raw lattice are excluded by this sufficient
condition. This isolates X on most deep transitions under the
actual law, with no assumption on coarse curvature or exterior.
It supplies no uniform collective D, F or lower starting BP.

The same known single-link smoothing gives a separate stop
condition for attempts to reuse a near-identity chart at these
deep levels. Select d disjoint interior effective plaquette
perimeters and one updated mark on each. With all other links
fixed, the conditional density of a mark is <=1+eta by
Theorem 161 (the conservative eta above is larger than eta_b).
A radius-r cap around each exterior-predicted centre has
conditional probability <=p=2(1+eta)r^3 by Haar isometry.
For any subset of s perimeters, conditional iteration costs p^s.
Hence the probability at least (1-delta)d match one of J
exterior-measurable prescribed centre lists is bounded by

    J 2^d p^ceil((1-delta)d).

At r=beta^(-1/4)/20 and fixed delta<1, J=exp(o(d log beta))
cannot produce a high-probability calm chart as beta grows.
Centres allowed to depend on refreshed interior variables are
a different label-information problem. This obstruction is
not a claim of slow mixing.

## 4. Why this still cannot be a full split: a discarded-label stop test

Adapt the **known** near-Haar phase mixture of v7 Proposition
133(ii), which shows failure of BP. The following modification
targets the current joint inequality, not a new general BP
counterexample. It is deliberately NOT a Wilson law or claimed
to be an effective Wilson law.

On an even fine torus L>=2m+4, choose a sign S uniformly in
{-1,+1}, a coordinate plane uniformly among six, and one of
the sixteen parity phases uniformly. Conditional on these
labels tilt the independent product Haar law by

    product_(selected plaquettes p) (1+S epsilon Re P_p),

where selected unit plaquettes have the chosen plane and bases
of the chosen parity. Here 0<epsilon<1. There are L^4/16
selected plaquettes; their edge sets are disjoint. Each has
Haar holonomy and tilt normalizes by integrating any perimeter
coordinate. The mixed fine law is smooth, positive, gauge
invariant, translation and coordinate-permutation invariant
(and also invariant under reflections since the phase is
uniform and Re P_p=Re P_p^-1). Given all other fine links any
one link's conditional density is a mixture of the densities
1+S epsilon Re(Au^±1 B), or Haar where unselected. Thus the
single-link bounds are exactly [1-epsilon,1+epsilon].
They can be arbitrarily tight.

Crucially, each selected plaquette has an edge not on ANY
straight length-two retained path: for either parallel pair,
one transverse coordinate differs by one, and cannot be even
for both. Pick an off-path edge for each selected plaquette;
disjointness makes these marks distinct. Integrating them
under product Haar eliminates every tilt factor, even with
all path coordinates fixed. The path links are therefore
exactly product Haar conditional on S and the other labels;
their straight products are exactly Haar independent of S.
The next-stage coarse BP is the Haar one (v7 Theorem 110),
not the failed terminal BP in the original counterexample.

Let f be the average of Re P_p over ALL six planes and bases.
Conditional on labels each selected face has mean
S epsilon/4 (Haar S^3 real-coordinate variance 1/4), and each
unselected face has an edge in no selected perimeter. To see
the latter, a different plane uses an unused direction;
in the same plane wrong transverse parity makes every edge
unused, and wrong longitudinal parity along one axis leaves
an edge parallel to that axis unused, since selected edges
in that direction have the prescribed longitudinal parity.
Its mean vanishes by integrating that unused edge. Consequently

    E[S f] = epsilon/384.

On the joint space including S, S is independent of the
actual coarse variables V. If Q=E[.|V], then E[S Qf]=0 and
Cauchy–Schwarz gives ||f-Qf||² >= (epsilon/384)^2. No
assumption Qf=0 is necessary. Conditional on the raw exterior
of an m-tail cube, the at most 6(m^4+2m^3) affected faces
can each change by at most 2. Therefore the conditional range
of f has width <=2(m^4+2m^3)/L^4 and the actual normalized
fine cube energy obeys

    D_f(f) <= (L/m)^4 ((m^4+2m^3)/L^4)^2
            = (m+2)^2 m^2/L^4.

For any fixed m and positive epsilon the ratio to
||f-Qf||² tends to zero as L grows. Thus even an exactly Haar
coarse law and arbitrarily strong uniform fine single-link
smoothing cannot imply a positive volume-independent fine
coefficient of the joint split. The local X estimate in its
weaker sequential form follows for this auxiliary law too,
from the single-link bound and disjoint updated path marks
(each product conditioned off its mark is a Haar isometry).
One must still prove a genuinely collective discarded-mode
bound for the actual Wilson pushforward, rather than use
local smoothing or the exact Haar endpoint as a substitute.
This example is a counterexample to that inference only;
it says nothing adverse about the true Wilson split.

The new actual-law X calculation uses v7 Lemma 163, Theorem
160 and the exterior target of 119, and the elementary
conditional chi-square/Cauchy–Schwarz contraction mechanism
(see Polyanskiy–Wu arXiv:1508.06025). The phase-mixture stop
test expressly adapts Proposition 133(ii). Neither the known
path smoothing nor that published BP obstruction is claimed
as a new result. The remaining mathematical obligation is
the true collective discarded response and unconstrained
joint energy, especially at shallow transitions; none is
formally closed by this note.
