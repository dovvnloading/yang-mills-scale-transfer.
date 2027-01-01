# Joint cube energy pays for the frustrated-sector obstruction

**Status:** handwritten analytic candidate on the actual fresh Wilson law and its straight coarse marginal. It removes the exact previously constructed rare-sector obstacle from *an alternative joint split*, not the unrestricted fixed-V fibre bound F. The remaining complement split is explicitly unproved. Exact finite controls are separate from any Lean formalization.

## 1. Which part of the state space is being paid for?

Fine side N divisible by eight, coarse side K=N/2, straight length-two products V, action as in [frustrated-ground energy](frustrated-equilibrium-probe.md). Let r=log(2)/(12 beta), beta>=1. On the full raw fine law mu, define the coarse-measurable, invariant event

~~~
E = intersection over all coarse 12 plaquettes p of {|P_p(V)+1|<r}.
~~~

The orientation stop test localized a gauge-invariant witness on a gauge-saturation of the summed-chordal ball of radius r around the frustrated V*. This saturation lies in E: the four coarse links around each 12 plaquette have total displacement at most r, so the plaquette product is within r of -1; conjugation preserves chordal distance to the center. The event E is larger than that orbit neighborhood. It is not the complement of the previously used coarse-good curvature condition; many rough fields are outside E.

Let m>=8 fine cube side, n>=4 coarse cube side with m>=2n, and N>=4(m+8) to avoid wraparound ambiguities. All cubes are translated periodic tail cubes. Use actual unaugmented physical outside-fine sigma fields and the actual marginal outside-coarse fields. Denote their conditional expectation operators by P_C and R_B respectively, and Q=E_mu[.|V]. Write

~~~
D_f(f) = m^(-4) sum_C ||f-P_C f||²_mu,
D_c(g) = n^(-4) sum_B ||g-R_B g||²_(mu_c),
s = (2n/m)^4,
Lambda_f = (N/m)^4, Lambda_c = (K/n)^4, s Lambda_c = Lambda_f.
~~~

Crucially P_C does NOT condition on all V. This is the physical cube energy on the left of the split, not the fibre form in the previous obstruction.

## 2. Uniform conditional cap upper bound including arbitrary exterior

For any raw fine link e, at fixed all other raw links its conditional density with respect to Haar on S^3 is proportional to exp(kappa dot(v,u)), with kappa<=6 beta. This is the six-staple law already used in prior notes. If kappa=0 take any unit mode v. On a chordal ball about v of radius (1+kappa)^(-1/2), the exponent drops by at most 1/2 from its maximum, because dot(v,u)=1-|u-v|²/2. The established Haar lower bound for radius a<=1 is a³/100. Hence the maximal conditional density is at most

~~~
100 exp(1/2)(1+kappa)^(3/2).
~~~

Any chordal cap of radius r<=1 has Haar mass at most 2r³: in spherical angle theta=2 asin(r/2)<=2r and normalized radial density (2/pi)sin²(theta), integrate using sin theta<=theta. Given other fine links, the coarse plaquette perimeter holonomy is a left/right translate of u or u^(-1) when e occurs in the perimeter, hence an isometry. Thus its probability of the central cap is bounded uniformly in all other links by

~~~
q = min(1, 200 exp(1/2)(1+6 beta)^(3/2) r³)
  <= min(1, 5 beta^(-3/2)).                                  (CAP)
~~~

For the last bound use log 2<1, exp(1/2)<2 and (1+6 beta)^(3/2)<=19 beta^(3/2). This is an upper bound for a *small cap at any prescribed center*, not a bound on the probability of an arbitrary non-small curvature. In particular put six negative parallel links at the transverse ±one-site neighbors of a chosen bottom perimeter edge, with every other raw exterior link +1. Each of its six Wilson staples is -1; the rest of the chosen length-two coarse plaquette perimeter is +1 (the opposite parallel side is two sites away). The mode of its coarse holonomy is then -1 with kappa=6 beta. For any fixed cap radius r0>0, the conditional probability outside that cap is at most 100 exp(1/2)(1+6 beta)^(3/2) exp(-3 beta r0²), by the same normalizer lower bound. It tends to zero. This is an explicit allowed raw exterior, not an equilibrium assertion; the joint result needs narrow caps, not merely a rough field.

### Disjoint witness packing and coarse conditioning

In every fine cube choose k_f=floor((m-4)/4) consecutive anchor positions per axis at step four, starting at the first even site of the lifted cube; every anchor is even and its full eight-link 12 perimeter lies inside the cube. Distinct anchors give disjoint link sets (at least four apart in some coordinate); the fixed outer margin and N assumption also handle periodic seams. There are k_f^4 such perimeters. In each choose one raw link. Conditioning on all other raw links includes the physical fine exterior and determines the other selected cap events, since perimeters are disjoint. Repeated tower conditioning and (CAP), without claiming independence, give

~~~
P_C 1_E <= q_f := q^(k_f^4)       for every fine cube C.       (F-CAP)
~~~

In a coarse cube choose k_c=floor((n-2)/2) positions per axis at step two starting at its first site; the 1x1 coarse perimeters lie inside and are disjoint. Each positive coarse edge's two raw straight-path links belong to no other coarse straight path (directions and even transverse coordinates distinguish them, with the longitudinal even/odd position choosing the edge). Thus a selected raw witness from an inner coarse edge is not fixed by the outside coarse fields. Given all other raw links, the coarse exterior is measurable and every other disjoint cap event is determined. Repeating exactly the tower argument under the raw law, then conditioning on the coarse exterior, yields

~~~
R_B 1_E <= q_c := q^(k_c^4)       for every coarse cube B.    (C-CAP)
~~~

R_B is for the actual pushed-forward law, not a new Wilson specification assumed on the coarse lattice. No conditional independence of coarse variables or arbitrary exterior cleanliness is used.

## 3. Localized actual split on E, without F

Take f_E=1_E f, g_E=Q f_E and k_E=f_E-g_E. By conditional Cauchy-Schwarz, ||P_C f_E||²<=q_f ||f_E||². Therefore

~~~
D_f(f_E)>= (1-q_f) Lambda_f ||f_E||².
~~~

Use orthogonality of Q and I-Q and the trivial coarse projection bound D_c(g_E)<=Lambda_c ||g_E||². Since s Lambda_c=Lambda_f>=1, it follows that

~~~
D_f(f_E) >= (1-q_f) [||k_E||²+s D_c(g_E)].                   (LOCAL-SPLIT)
~~~

This is an actual joint fine/coarse split on the entire subspace supported on E, for arbitrary square-integrable tests and no F hypothesis. It covers the prior invariant orientation witness and its positive-mass orbit neighborhood. It also exhibits why that small fibre quotient does not imply a small physical split quotient: a joint fine update is allowed to leave the narrow coarse sector, and conditional probability to stay there is superpolynomially small even under arbitrary exterior. There is no need to prove an orientation gap on E itself.

## 4. Gluing: control the cross terms with no factor counting all cubes

A split on E alone is insufficient: the complement energy can destructively interfere with E under conditional projections. Define for each fine cube C the exterior-measurable event J_C that every coarse-12 cap witness whose raw perimeter edges are entirely outside C holds. Then E subset J_C and P_C f_E supported on J_C. For any state U not in E, choose one violated witness (a coarse 12 plaquette whose product lies outside its cap). If J_C holds, that witness must have at least one raw perimeter edge in C. Its tails occupy the fixed 2x2 tile plus boundary and fixed transverse coordinates, so there are at most (m+4)^4 such translated cube origins, including periodic seams. Hence pointwise on E^c,

~~~
m^(-4) sum_C 1_(J_C) <= B_f := (1+4/m)^4.                     (OVERLAP)
~~~

This is a deterministic *exterior compatibility* count, not a probability or an estimate depending on N. There is an identical coarse statement with J_B requiring cap witnesses whose coarse perimeter edges are all outside B and B_c=(1+2/n)^4. For a complement-supported g, sums of ||1_J g||² have these bounds.

For f_H=1_(E^c) f (H denotes the complement), disjoint supports imply
< (I-P_C) f_E, (I-P_C) f_H > = -<P_C f_E,P_C f_H>.
Moreover ||P_C f_E||²<=q_f ||f_E||² and ||1_(J_C)P_C f_H||²<=||1_(J_C)f_H||². Use weighted Cauchy-Schwarz across cubes and (OVERLAP), then (LOCAL-SPLIT)'s preceding stronger localized energy bound, to obtain

~~~
m^(-4) sum_C |<P_C f_E,P_C f_H>|
 <= sqrt(q_f Lambda_f ||f_E||² B_f ||f_H||²)
 <= sqrt(q_f B_f/(1-q_f)) sqrt(D_f(f_E)) ||f_H||.
~~~

Young's inequality supplies for any epsilon_f>0 with q_f<1,

~~~
D_f(f) >= (1-epsilon_f) D_f(f_E) + D_f(f_H)
          - d_f ||f_H||²,
d_f = q_f B_f/[epsilon_f(1-q_f)].                            (F-GLUE)
~~~

For g=Q f, E is coarse-measurable so g_E=1_E g and g_H=1_(E^c)g. Exactly the same calculation using R_B, (C-CAP) and coarse overlap gives the needed **upper** comparison:

~~~
D_c(g) <= (1+epsilon_c) D_c(g_E) + D_c(g_H) + d_c ||g_H||²,
d_c = q_c B_c/[epsilon_c(1-q_c)].                            (C-GLUE)
~~~

The sign difference matters. Bounding cross terms simply by the number of all cubes would leave Lambda_f or Lambda_c multiplying the error. (OVERLAP) uses the actual conjunction structure and avoids that volume factor even for arbitrarily concentrated tests. The general projection inequalities are commonplace; their two real conditional probability inputs and exact exterior-compatibility charge are the substantive Wilson application.

## 5. Exact remaining hypothesis and near-unit losses

Suppose, as a separate open problem, we establish for every complement-supported f_H on the actual measure, with constants a,b in (0,1],

~~~
D_f(f_H) >= a ||f_H-Q f_H||² + b s D_c(Q f_H).                (H-SPLIT)
~~~

This is a joint split restricted by support; its projections remain those of the unrestricted actual law. It is NOT a restricted measure conditioned on E^c, nor the stronger sector-uniform F. No proof of (H-SPLIT) is supplied here.

Take 0<epsilon_f<1 and epsilon_c>0. Apply (LOCAL-SPLIT), (F-GLUE), (H-SPLIT) and (C-GLUE). The two fibre residuals have disjoint coarse supports, so their squared norms sum exactly to ||f-Q f||². Choose

~~~
a' = min(a,(1-epsilon_f)(1-q_f)),
b' = min(b,(1-epsilon_f)(1-q_f)/(1+epsilon_c)),
d = d_f + b' s d_c.
~~~

Center f by its global mean before decomposing (energies and f-Qf are unchanged; centered f_H may not have mean zero, which is allowed by H-SPLIT). Since ||g_H||²<=||f_H||²<=Var_mu(f),

~~~
D_f(f) >= a' ||f-Q f||² + b' s D_c(Q f) - d Var_mu(f).        (JOINT)
~~~

If the actual coarse law has normalized BP(n,omega) with omega>0, then Var_mu(f)=||f-Qf||²+Var_mu_c(Qf) <= ||f-Qf||²+D_c(Qf)/omega. Consequently (JOINT) gives

~~~
D_f(f) >= (a'-d)||f-Qf||² + (b' s-d/omega)D_c(Qf),
~~~

provided both shown coefficients are positive. This is precisely the alternative split with full measure and explicit error, conditional on complement split and the coarse starting inequality. It shows how the specific known obstruction can be paid without requiring F there.

Set epsilon_f=sqrt(q_f), epsilon_c=sqrt(q_c) when 0<q_f,q_c<1. The relative losses in a',b' and d are O(sqrt(q_f)+sqrt(q_c)), with constants from B_f,B_c independent of N; q_f,q_c shrink rapidly when widths grow, as powers of the single-cap upper bound. If n is comparable to m, s stays above a fixed positive constant. On sequences for which the q-losses are summable, existing lower coarse BP and complement constants bounded away from zero allow summably small degradation of the coarse coefficient. This is a conditional statement, not a proof of summable losses for the recursively pushed-forward laws: the CAP estimate was proved on the fresh fine Wilson law and its first actual pushforward only.

## 6. Local conjunction variant

The gluing calculation also applies to E_A requiring the same narrow caps only on a deterministic nonempty subset A of coarse plaquettes (or different prescribed central signs). Call a cube active if its updated links touch at least one perimeter from A. Inactive cubes have E_A exterior measurable, so their cross terms vanish exactly. For every active fine cube choose one raw perimeter link that it updates; for every active coarse cube choose a raw link on an updated coarse perimeter edge. The conditional bound is at least (CAP) with q, even if no whole witness perimeter lies inside. Stronger q^K applies whenever K disjoint witnesses are touched with distinct selected links. On any state outside E_A, some witness in A is violated, and exterior compatibility still forces the cube to touch that witness. The fine and coarse overlap bounds B_f, B_c therefore apply unchanged.

With Lambda_act equal to the weighted count of active cubes, D(f_EA)>=(1-q) Lambda_act ||f_EA||². A single witness edge is contained in exactly m^4 fine (or n^4 coarse) tail cubes, giving Lambda_act>=1. Weighted Cauchy-Schwarz now uses Lambda_act rather than Lambda_f or Lambda_c, and it cancels against this localized lower bound. The same F-GLUE and C-GLUE therefore hold for any such conjunction, with q instead of q_f or q_c. In particular a test concentrated on a local cap alone already has actual joint dissipation; one need not impose an entire-torus event to get a non-extensive cross-term charge.

For a local conjunction, Lambda_act need not equal the normalization Lambda_f, so LOCAL-SPLIT's near-unit bound on *arbitrary external coarse energy* does not automatically follow. Nor can we glue all local cap events successively and ignore the number of sectors; the resulting sum of errors or overlaps could be extensive. A broad defect decomposition requires an additional controlled disjoint/local-energy accounting. The global E result in sections 3–5 has all cubes active and the exact normalized localized split.

## 7. What this resolves and does not

- It directly controls the explicit almost-central frustrated sector carrying the previous short-width invariant fibre obstruction in the full physical split, even for tests concentrated wholly inside it. The gluing handles cross terms with arbitrary complement functions without paying the number of ambient cubes.
- It does not resolve every rough configuration. Near-central caps of radius O(1/beta) are narrow; a fixed positive-radius bad region can be probable under some adversarial conditional law. A general union of sector neighborhoods can have large conditional probability and lose the one-violated-witness overlap property. No statement treating all rough data as negligible is valid.
- The remaining target is (H-SPLIT) on the complement, in particular less globally structured rough configurations at actual widths. It must be proved with the unrestricted physical projections, not by extrapolating the controlled-coarse fixed-fibre theorem. Alternatively develop a local defect cover with controlled overlap and genuine joint conditional probabilities for a broader class. No mass-gap, full F or Lean theorem is claimed.

Prior art: [Bhattacharjee et al. v7, Theorem 114, Remark 123 and Corollary 74 proof](https://hexagonmath.org/pdf/2610.00341v7) gives the split interface and exact raw SU(2) one-link family. [Madras–Randall, Theorem 1.1](https://randall.math.gatech.edu/r-factor.pdf) gives general overlapping restriction/projection chain gap comparison. Here the key new scoped application is the explicit conditional cap and exterior support for a conjunction across the actual straight-product law, and the two-sided joint projection gluing. This is not a priority or independent-review claim.
