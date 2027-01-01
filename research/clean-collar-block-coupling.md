# Full-block one-link transport on a clean collar: a partial advance toward (F)

Status: handwritten candidate for the **unrestricted updated links of one fresh Wilson block**, conditional on fixed coarse V and specified clean exterior data. No full-law fibre gap, unrestricted boundary contraction, or mass-gap claim. See the [admission record](admissions/clean-collar-block-coupling.json).

## 1. The precise live obligation

The original target is (F) of [buffered-transfer §1 and §6](buffered-transfer.md): a uniform variance inequality against translated canonical free-link cube updates. The existing [adaptive-defect §6](adaptive-defect.md) controls a protected central marginal given arbitrary fine exterior, but weak mixing of one core does not yield a coupling of a whole cube under a single boundary-link change. In particular, a coupling that agrees on the deep core but may disagree throughout a boundary strip of thickness t can cost order t m³ for a cube of side m. The overlap criterion below instead needs order m or less.

The block-coupling criterion is established mathematics ([Weitz, Theorem 2.7 and §3.4](https://web.stanford.edu/~montanar/TEACHING/Stat375/papers/weitz1.pdf)); the localized covariance and mixed-score machinery are also established in related charts ([Bhattacharjee et al. v7, Theorem 485 and Lemma 489](https://hexagonmath.org/pdf/2610.00341v7#page=270)). Our candidate is an adapter for the exact canonical fibre using known local Hessian and reset estimates, not a new general coupling theorem.

A useful adverse control clarifies why the spatial decay must be quantitative in beta. On a four-dimensional torus of side N>2m+2, take independent scalar Gaussian rows along one axis with precision beta(5I−A), where A is the row adjacency. Changing one exterior row endpoint by one shifts the means on the m-site affected segment by (5I−A_segment)^(-1) times the endpoint vector. Every entry is positive by the Neumann series, and the shifts decay exponentially in distance. At fixed m as beta grows, the two equal-covariance one-coordinate Gaussian marginals have TV tending to one for every shifted coordinate. Any coupling therefore creates almost m raw disagreements on each of the 2m³ affected adjacent cubes, while m⁴ cubes erase the initial difference. Raw Hamming coupling of fixed-size cube updates can be expansive despite massive exponential localization. In a sum-of-absolute-displacements metric, coupling with shared centered Gaussian noise instead costs at most 1/3 per affected cube (by the column-sum Neumann bound); it contracts. This is a counterexample to the inference from exponential decay alone, not a Wilson counterexample. We keep a beta-growing block size below to avoid this particular failure. A continuous displacement coupling such as the approach of [Ollivier](https://arxiv.org/abs/math/0701886) is another route, but would require estimates proportional to arbitrarily small exterior perturbations, including errors from leaving a chart.

## 2. Clipped adaptive resets give actual full-block small-field mass

Fix V and a finite update set B of canonical free links (a cube, or any subset of it). Write d_e, c_p, P_A, T_A and E_A,B_A,C_A as in adaptive-defect §1; fixed links have d_e=0. All frozen exterior values are held fixed. Let δ=1/2048 and take 0<r≤δ/32. For each tail x of an updated link, set

```
A_j = { e∈B : periodic sup-distance(tail(e),x)≤2j },
E_j = E_(A_j).
```

Choose k=128+8 ceil(log₂(1/r)), J=4800k, W=4J+1, M=4(W+4)^4. The reasons for the larger growth rate and padding are explicit below. Impose the following **local, checkable** premises for every seed x:
- C_(A_J)≤r²/400, where the plaquette sets use the actual paths and incidents of the clipped set.
- The sum of d_e² over frozen free links outside B in the union of required collars of A_j, 0≤j≤J, is ≤r²/4800. All these links have tails within distance 2J+2 of x and are in the two-tail padding of B. A sufficient condition is d_e≤r/sqrt(4800 M) on the two-tail outer padding of B. All exterior links outside the required collars are irrelevant.

In particular, there is **no requirement on distant rough exterior links**. This is stronger than the previous protected interior claim in one respect: it permits a seed immediately on the update boundary. It compensates with a genuinely stronger clean collar hypothesis.

Suppose some seed link in B has d_e≥r. Then E_0≥r². The exact path support gives
```
B_(A_j) ≤ E_(j+1)−E_j + r²/4800.
```
The first term includes links inside B but outside A_j; the second accounts for clipped, frozen boundary links which must not be silently counted in a later updated shell. If B_(A_j)>E_j/2400 for all j<J, then E_(j+1)>(1+1/4800)E_j. Every 4800 steps doubles the energy, so E_J>2^k r². But E_J≤16W^4 and, with m0=ceil(log₂(1/r)), W≤2^22(m0+1)≤2^(22+m0). Thus 2^k r²≥2^(128+6m0)>16W^4. This contradiction supplies j<J with E_j≥r² and B_(A_j)≤E_j/2400. Also C_(A_j)≤C_(A_J)≤r²/400.

The exact reset bound (2) of adaptive-defect applies on this deterministic clipped A_j, with comparison radius η=r/(50M). For any point satisfying the last three inequalities, reset to any configuration in its product comparison ball gains at least r²/160 in its Wilson action. The ball is a subset of the **unrestricted** heat-bath variables. Comparing the conditional Haar-weighted integrals, then using the tower property and summing the deterministic j choices, gives
```
μ_B({some updated link at x has d_e≥r} | V, outside B)
 ≤ q := min(1, J(24 η^(-3))^M exp(-β r²/160)).
```
The clipped family may be disconnected or empty at some radius; only a seed event with E_0≥r² is relevant. The inequality uses no independence of excursions.

Take r=a=min(δ/32, β^(-1/4)); for large beta it equals β^(-1/4). The product positive Cartesian chart K_B of half side a contains every link with d_e<a (an antialigned link cannot meet that condition). For B contained in a side-m cube, its full heat-bath mass outside the chart is at most m^4 q, by the seed union bound. As β→∞, log of the entropy prefactor is O((log β)^5), while βr²=√β, so q≤exp(−√β/320) eventually. No numerical practical threshold is asserted. This is useful for m≤a fixed polynomial in β, not indiscriminately for exponentially large m.

## 3. Arbitrary-shape conditional score and joint maximal coupling in the common chart

Keep V fixed, and consider two exterior assignments differing at one frozen free link j. For the comparison assume the needed P_B∪T_B reference plaquettes all have deficit ≤δ/2, and that every frozen free link in them is in the same Cartesian box of half side a. The premises in §2 imply these conditions for sufficiently small r=a: each needed reference plaquette lies in P_(A_J)∪T_(A_J) for some seed, and the fixed exterior d_e are ≤r/sqrt(4800M) on those plaquettes. Interpolating the differing exterior j in its chart preserves the local hypotheses; the remaining variables of B and all future revealed pins lie in the common box. The local Hessian and weighted covariance estimates of nonlinear-fibre §§2,4,6 hold for **any subset of unpinned variables**. This is essential: the conditional domain after revealing coordinates can have arbitrary holes, and distant frozen values need not be calm.

Let e be an as-yet unrevealed updated link. Condition both measures on identical values of any earlier revealed links in K_B. Consider its marginal density p_t(u_e) while j interpolates with coordinate speed ≤4a. For distance d=periodic sup-distance(tail(e),tail(j))≥2, the direct mixed derivative between e and j of the negative log-density is zero. Integrating out the other remaining coordinates z gives the same mixed log-normalizer identity as restricted-buffered-collective §2. The gradient of each directional score in z has norm at most 24β times its direction norm: each off-link Hessian block is a sum of plaquette terms, each with norm ≤(4/3)β, and there are at most 18 partner occurrences per row or column. Its support is the shared-plaquette neighbors of the corresponding link. The two supports are separated by at least max(0,d−2), regardless of holes. Hence for every unit direction b of u_e,
```
|∂_t ∂_b log p_t(u_e)| ≤ (160/β) (24β)(24β·4a) exp(−max(0,d−2)/400).
```
This bound holds everywhere on the e box with the other pins fixed. After integrating t and the e chart segment (diameter ≤4a), the oscillation of the log ratio of the normalized marginal densities is at most
```
Δ_e = 1474560 β a² exp(−max(0,d−2)/400).
```
By normalization the density ratio lies between exp(±Δ_e). TV is at most min(1, exp(Δ_e)−1) ≤ min(1,2Δ_e) (for Δ_e≥1/2 the latter bound is trivial). If d<2 use the trivial TV≤1. In all cases the one-link marginal TV on any common pinned slice is bounded by
```
b(d)=min(1,A_β exp(−max(0,d−2)/400)),
A_β=max(1,2949120 β a²).
```
This is a reuse of the known score method on a specified local conditional slice, not a new general strong-mixing theorem.

Now couple the two **joint** chart-restricted block laws by revealing each free-link coordinate in nonincreasing distance to j. At each step until the first unequal pair, all previously exposed coordinates are common chart pins, so the conditional marginals admit a maximal coupling with failure probability at most b(d). If a first disagreement occurs at distance d, finish the coupling arbitrarily using the correct remaining conditional distributions. All earlier distant coordinates already agree; every possible subsequent disagreement has tail within distance d of j. The Hamming cost is therefore at most H(d)=4(2d+1)^4 on that event. Conditional probabilities here are bounded before the first failure; no independence between pins or marginal draws is assumed.

For R0=max(2,ceil(2+800 log A_β)), the expected number of unequal updated links is bounded by
```
W_H(ν_0,ν_1) ≤ H(R0) + Σ_(d>R0) H(d)^2 A_β exp(−(d−2)/400)
                ≤ H(R0) + K0,
K0=Σ_(d≥3) 16(2d+1)^8 exp(−(d−2)/800) <∞.
```
The count uses at most H(d) possible links in each distance shell (a deliberately loose bound) including periodic wrap and disconnected shapes. For d>R0, A_β≤exp((d−2)/800), giving the final inequality. Thus the chart-restricted expected Hamming cost is O((1+log β)^4) for a=min(δ/32,β^(-1/4)), uniformly in block and torus size subject to its local collar hypotheses. A first-failure decomposition is what makes this a valid joint coupling, as opposed to adding independently optimal marginal couplings that may not be jointly realizable.

## 4. Couple the actual unrestricted block updates and compare to the (F) budget

Let μ_0,μ_1 denote the unrestricted conditional Wilson update laws under the two exteriors in §2, and ν_i=μ_i conditioned on K_B. By the clipped reset estimate, TV(μ_i,ν_i)≤m^4 q. Couple each full conditional law to its restriction by maximal coupling. Hamming distance on the block is at most 4m^4; gluing these couplings to the joint chart coupling above gives
```
W_H(μ_0,μ_1) ≤ H(R0)+K0+8m^8 q.                     (BC_clean)
```
Here W_H is the infimum of expected Hamming distance for the full one-block update laws; the explicit coupling supplies an upper bound. The updated region is not chart-restricted in (BC_clean). The clean collar and local coarse curvature budget remain hypotheses. Taking m=ceil((1+log β)^5), the right side is o(m) as β→∞. The bound also permits any fixed larger polynomial-in-β block size with adequate growth. If m is too large for the q error, one cannot invoke the last asymptotic.

For the cube form of (F), there are N^4 translated cubes. Each free link belongs by its tail to exactly m^4 cubes; if two configurations differ only at that link, these updates can erase it exactly by using an identical draw because their complements agree. At most B_m=(m+2)^4−m^4 translated cubes do not contain it but can see it through shared plaquettes (for m+2≤N). All other updates can be identical. The sufficient budget for expected new disagreements per affected block is
```
W_H ≤ m^4/(2 B_m).
```
That budget grows linearly in m. Thus (BC_clean) meets it asymptotically for the stated polynomially growing clean-collared cubes. If the same budget held for **all** affected blocks and all exterior pairs at fixed V, the established block-coupling criterion would give one-step Hamming contraction ≤1−m^4/(2N^4). By the usual coordinate-by-coordinate path argument on this finite product, pairwise Hamming transportation contraction follows for arbitrary configurations. Every bounded measurable test is Lipschitz for bounded Hamming distance, so the Markov operator contracts this Lipschitz seminorm; iteration and integration against the stationary law give the geometric bound on centered bounded tests with an N-dependent prefactor. For the reversible uniform heat-bath kernel, the corresponding L² spectral gap is then at least m^4/(2N^4) by the spectral theorem and density of bounded tests. This uses the standard contraction principle, not unverified finite-spin assumptions for a continuous chordal metric. Its Dirichlet form is (m^4/N^4) times the normalized canonical cube form. Applied uniformly in V, such a result would give C_F≤2. No implication concerning the physical transfer-matrix gap is made.

**What remains:** (BC_clean) establishes the bound for sufficiently clean fixed collars and locally coarse-good V only. A generic full-law exterior may have dirty links arbitrarily near the update boundary. Their effect cannot be charged by an unweighted rarity bound, nor may one restrict the Markov chain to clean configurations. In addition the transfer recursion requires (F) at its actual cube widths; the full-block union error 8m^8q only controls moderate m, not necessarily the exponentially growing scale-transfer cubes. An appropriate sparse-defect coupling/energy comparison must treat the rough collar and eliminate the large-block union loss (or prove a valid comparison with the actual larger normalized cube form). This is the immediate unresolved part of the roadmap. The result does not establish unrestricted F, nor does F alone settle X or the collective loss.

## Validation boundary

The independent checker enumerates 8,348 required collar rows across clipped seam-containing/perforated regions, including 7,802 frozen rows; the clipped budget cannot ignore them. An exact rational quaternion example at a boundary gives reset gain 12000008/1000001 with a nonzero clean fixed neighbor; the earlier dirty six-staple control gives gain −12. Six clipped growth arithmetic fixtures pass. An exact joint coupling of opposite-parity two-coordinate distributions has zero separate marginal TVs but Hamming cost one; sequential conditional coupling preserves both joint laws. Five exact Gaussian row precision solves confirm positive shifts and absolute sum ≤1/3, supporting the fixed-width adverse control. These test support, arithmetic, and coupling failure modes only; they are not evidence of unrestricted Wilson mixing or an independent proof of the analytic bounds. No new Lean theorem is added.
