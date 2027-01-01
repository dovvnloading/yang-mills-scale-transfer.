# Full-block one-link transport on a clean collar: a partial advance toward (F)

Status: handwritten candidate for the **unrestricted updated links of one fresh Wilson block**, conditional on fixed coarse V and either the clean-collar data of §§2–4 or the eligible-annulus condition in §5. Section 6 bounds too many dirty annuli by a weighted cube-energy defect on a locally coarse-good sector. No full-law fibre gap, unrestricted boundary contraction, or mass-gap claim. See the [admission record](admissions/clean-collar-block-coupling.json).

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

**What remains:** (BC_clean) establishes the bound for sufficiently clean fixed collars and locally coarse-good V only. A generic full-law exterior may have dirty links arbitrarily near the update boundary. Their effect cannot be charged by an unweighted rarity bound, nor may one restrict the Markov chain to clean configurations. In addition the transfer recursion requires (F) at its actual cube widths; the direct full-block union error 8m^8q only controls moderate m. Section 5 replaces that union step with local sequential screening and specifies when the same coupling budget holds on much larger cubes. The remaining roadblock is rough collars with too few eligible separating bands. The result does not establish unrestricted F, nor does F alone settle X or the collective loss.

## 5. Successive separating annuli: remove the large-block union loss and tolerate some rough collars

This refinement replaces the last whole-block truncation step, rather than strengthening its constants. Coupling on a shared Markov separator and continuing outside it is a known principle (see [van den Berg and Maes, Disagreement Percolation in the Study of Markov Fields](https://projecteuclid.org/journals/annals-of-probability/volume-22/issue-2/Disagreement-Percolation-in-the-Study-of-Markov-Fields/10.1214/aop/1176988728.pdf)). The proposed integration here is a **uniform conditional joint coupling on a locally eligible annular separator**, even after failed earlier separator draws with arbitrary values, together with a quantitative count of skipped rough annuli. It removes the factor m⁸q in (BC_clean) without claiming uniform eligibility of the annuli.

Keep V fixed, let B be the actual free-link cube update of side m, and let the two frozen exteriors differ only at a single link j. Unlike §4, the differing link and any common frozen exterior links may be arbitrarily rough provided enough of the annuli below are eligible. Write ρ(e) for periodic tail sup-distance from j; it changes by at most one within a shared plaquette. Use a=r=min(δ/32,β^(-1/4)), J,M,q and the clipped seed bounds of §2. Choose h≥4, put L=2(h+2J+4)+2 and define the deterministic annular candidates at R_i=iL for i=1,2,...,2K, where K=ceil(8 log₂(m+1)):

```
S_i={e∈B: ρ(e)=R_i},
A_i={e∈B: |ρ(e)−R_i|≤h},
A_i^+={e∈B: |ρ(e)−R_i|≤h+2}.
```

A candidate is **eligible** if, at every seed in A_i^+, the local clipped growth neighborhood in B satisfies C_(A_J)≤a²/400 and the fixed original B-exterior collar charge is ≤a²/4800 for both exterior configurations; additionally every frozen free link needed for the local Hessian of A_i is in the common a box. The clipped-growth premises imply the last property for the relevant links if the fixed boundary charge is checked on their required collar. Eligibility depends on V and the original frozen exteriors, not on the yet-unrevealed draw. A rough exterior link can spoil an intersecting enlarged annulus, but need not spoil distant annuli. A nonempty ring whose surrounding band is ineligible is skipped, not conditioned to be good. Empty separators are valid if they disconnect the near and far portions, including when no far links remain. The expanded annular bands of halfwidth h+2J+4 are disjoint: neither the already revealed separator links nor their arbitrary values can enter the next band. This is an exact distance assertion also on the periodic torus.

### Uniform conditional joint TV on one eligible separator

Suppose any previous separators were revealed in each copy, with possibly distinct and rough values. Conditional on those histories and the original frozen B exterior, the remaining law is still the canonical Wilson Gibbs law with additional pinned free links. For a seed in A_i^+, all its clipped update sets are contained in the still-unrevealed larger annular band. Their frozen collar costs are those of the original B exterior, checked by eligibility; no earlier pins enter any required plaquette. Thus the clipped reset comparison and its conditional tail q apply to the history-conditioned law, uniformly over those histories: first condition on the complement of each deterministic clipped growth update (including the previous pins), and then use the tower property. The probability that at least one free link in A_i^+ is outside its a box is at most

```
η_i ≤ (2(R_i+h+2)+1)^4 q.
```

This bound is local to the annulus, not the entire cube. On the good event, condition on the outside of A_i; the artificial boundary to the inside and outside of the annulus in B lies in its chart, and the original B exterior has the clean checked collar. The conditional A_i law is its restricted Cartesian Wilson rectangle. Compare any two such laws arising from either copy or any two values of their artificial collars. The original boundary perturbation j and all earlier revealed pins are outside the expanded band and no term containing them belongs to the annulus action. The other original B exterior values are common. Interpolate only the artificial fixed chart collar coordinates, with speed ≤4a per link. Let C_i be the artificial free-link collar: links inside B but outside A_i whose fixed values occur in plaquettes needed by A_i. The variable-dependent part of its derivative score is supported in the near-facing edges at the artificial annulus boundaries, at radial distance at least h from S_i. For a unit direction b of the full S_i coordinate vector, the other score has near gradient supported at radial distance at most one from S_i. The two supports in A_i∖S_i have shared-plaquette graph distance ≥max(0,h−2); the same local Hessian and weighted covariance apply on this arbitrary slice. By the row/column bound 24β for mixed link Hessians,

```
||∇_S log(p_1/p_0)|| ≤ 368640 β a sqrt(|C_i|) exp(−(h−2)/400),
osc log(p_1/p_0) ≤ Δ_i =
    1474560 β a² sqrt(|C_i||S_i|) exp(−(h−2)/400).
```

The direct mixed derivative vanishes because the artificial collar shares no plaquette with S_i. Here p_t is the normalized joint density of all S_i coordinates in the common chart; the factor sqrt(|S_i|) is its product-box diameter. Normalization gives TV≤min(1,2Δ_i) as before. The bound holds for every pair of allowed artificial collar values and every earlier history, not just for averaged boundary scores. Mixing over artificial collar values in each history-conditioned good law preserves this TV diameter. Returning to the full laws costs at most their two probabilities of failure of the local chart, so their **joint separator marginals** satisfy

```
TV(μ_0(S_i|history_0), μ_1(S_i|history_1))
 ≤ min(1, 2η_i+2Δ_i) .                              (SEP)
```

No whole-block restriction or independence of histories was used.

### Couple at the first agreeing separator

Attempt eligible separator marginals in increasing radius using a maximal coupling conditional on each copy's own previously revealed values. On a failed joint coupling retain both draws and proceed to the next eligible separator; the next band is always disjoint from all earlier pins, so (SEP) applies also on conditional failures. Once S_i agrees, condition on it and the histories. There is no plaquette with a free tail below radius R_i and another strictly above R_i, since distance changes by at most one within a plaquette. Fixed V is common, the only differing original exterior link j has radius zero, and all earlier revealed pins are inside. The two conditional laws for free links of B with radius strictly greater than R_i are therefore identical, by exact factorization of the Wilson action with the separating coordinates fixed. Couple this far region identically. Finish the near region using any coupling of its correct conditional laws. This construction preserves the full Gibbs-update marginals by successive conditional sampling. If a separator is empty the same Markov argument applies without a random draw. It is not an assumption that the two whole configurations agree inside the ring.

For any fixed p>0 impose log(m+1)≤β^p. With h=ceil(10000(p+2) log β)+4, both L and the clipped radius are O(log β), and the radius of the largest considered annulus is at most 2K L=O(β^p log β). Consequently both the local tail union η_i and Δ_i tend to zero uniformly across the at most 2K eligible annuli as β grows: βa²≤√β, the cardinality factors are polynomial in β, the exponential in h beats that polynomial, and q≤exp(−√β/320). For sufficiently large β, each eligible joint attempt fails with conditional probability ≤1/2, even after all earlier failures. The conclusion is asymptotic and uses the stipulated local coarse/clean-collar premises on each eligible annulus.

The same proof permits increasing L by any O(log β) amount; below we enlarge it to separate possible dirty witness updates as well. Let b be the number of ineligible candidates among the first 2K, and suppose b≤K (unless all remaining free links already lie in the ball, in which case stopping earlier costs no far disagreement). The k-th eligible radius is at most (k+b)L. The probability of reaching that attempt is ≤2^(−k+1), by conditional multiplication, not independence. The cost if it succeeds is at most H((k+b)L)=4(2(k+b)L+1)^4. Cap the procedure after K attempts, coupling the remaining block arbitrarily on total failure. This gives the whole-block transport estimate

```
W_H(μ_0,μ_1) ≤ Σ_(k=1)^K 2^(−k+1) H((k+b)L) + 4m⁴·2^(−K)
              ≤ C L⁴(1+b)^4 + 4,                    (BC_annuli)
```

where C is absolute (the fourth moment of a geometric tail is finite). The failure cost is bounded because K≥8 log₂(m+1). No m^8 q term remains. In the clean case b=0, this gives O((1+log β)^4) at widths as large as exp(β^p); at sparse ineligible bands it is the number and radial arrangement of spoiled bands, not the entire-cube chart event, that now matters. In particular for m large relative to L⁴(1+b)^4, (BC_annuli) meets the m⁴/(2B_m) erasure budget in §4. Scattered rough links need not all be absent; even an arbitrarily bad patch around j is permitted if sufficiently many separated eligible annuli remain.

### Exact remaining obligation

This removes the large-block union obstruction *for the eligible-annulus scenario*, and replaces the earlier uniform clean collar by a weaker deterministic screening requirement. It does **not** claim that arbitrary rough collars have enough eligible annuli, or that coarse curvature is uniformly small. A single bad rim link in each radial band can defeat the selection, even when dirty links have small global density. The next required bound is on the weighted cost of many spoiled annuli or a different screening geometry tolerating them, in the actual cube Dirichlet form. The adaptive-defect bounds can charge locally excess links conditional on a surrounding update, but that is not by itself a coupling for histories with arbitrary dirty boundary data or a relative operator bound for every L² test. No inference to unrestricted F or a physical mass gap is made.

## 6. A conditional weighted penalty for too many spoiled annuli

The deterministic screening result needs an energy estimate for the event that too many annuli are dirty. The following obtains that specific penalty under a local coarse-curvature allowance, rather than appealing to an unweighted small probability or requiring a globally clean field.

For the same a, M and clipped growth parameters put τ=a/sqrt(4800M), s=τ/2. Let J_d,W_d,q_d be the **unclipped** adaptive-defect §§2–4 growth parameters and conditional excess-tail bound for threshold s. In particular its updates are allowed to change the future frozen collar links, not just the original B variables. The asymptotic βs²=Θ(√β/(log β)^4) dominates its log entropy prefactor O((log β)^5), so q_d≤exp(−βs²/320) eventually. Keep H_*=h+2J+4 and enlarge separation to L=2(H_*+2J_d+2)+2, still O(log β). For candidate i define the conservative dirty band event

```
E_i = {some free link outside B with |ρ(e)−R_i|≤H_* has d_e>τ}.
D_i = {all free links with |ρ(e)−R_i|≤H_*+2J_d+2}.
```

The D_i are disjoint by the chosen spacing; their definitions are deterministic, and E_i is measurable on D_i. Each possible dirty witness has its complete adaptive growth family contained in D_i. For this step require the **coarse-data condition** C_*(y;s)≤s²/400 for all relevant tails in the local enlarged screening neighborhood, where C_* is the full reference-curvature budget of adaptive-defect §3. Also impose the clipped reference-curvature budget at a on the full, unclipped radius-2J growth neighborhood about each relevant tail. Equivalently require the smaller s²/400 allowance on the larger of the two required radii. These are distinct growth scales: J=4800 k(a) while J_d=2400 k(s); s<a alone does **not** imply J_d≥J. Without the separate clipped budget the conclusion that absence of E_i suffices for eligibility need not follow. On this coarse-good condition, every seed with d_e>τ=2s obeys E_0≥s²+400 C_*, so the conditional tail q_d applies to it. Absence of E_i suffices for eligibility in §5 since every needed frozen collar link is then ≤τ. Original pairs differing only at j have the same values in these bands; j is at radius zero and is not in any expanded band. Thus this dirty-band condition is common to both copies.

By the tower property from each deterministic witness update inside D_i and a union over its possible seed tails,

```
P(E_i | V,z_(D_i^c)) ≤ P_* :=
 min(1,(2(R_(2K)+H_*+1)+1)^4 q_d).
```

For any subset I of band labels, multiply these conditional bounds successively: E_j for j≠i is measurable outside D_i, and the conditioning on V and the complement of their union does not involve D_i. Each factor is uniformly bounded by P_*. Hence

```
P(∩_(i∈I) E_i | V,z_(∪D_i)^c) ≤ P_*^|I|.
```

No independence of the Wilson fields or of dirty labels was assumed. Let C_j be the deterministic centered cube containing all D_i, of side w=2(R_(2K)+H_*+2J_d+2)+1 (use the whole torus if this side would exceed its size). The witness disjointness also holds with periodic distance, absent bands being empty. The probability that there are at least K dirty bands is bounded after conditioning on the complement of this enclosing update:

```
P(E_overspoiled | V,z_out(C_j)) ≤ binom(2K,K) P_*^K ≤ (4P_*)^K.
```

The actual failure of the sufficient condition b≤K is included in this event. If log(m+1)≤β^p, P_* tends to zero faster than every inverse power of β, and the last bound has exponential decay in K with an improving rate. This provides local conditional rarity of an entire collection of dirty barriers, not just a single high-deviation link. It is precisely important that the larger D_i, not merely the smaller annular separators, are disjoint.

Applying the already-established weighted conditional projection calculation of local-defect §3 to the enclosing update, for every square-integrable fibre test f at the indicated fixed V:

```
E[f² 1_(E_overspoiled) |V]
 ≤ 2 E Var(f | V,z_out(C_j)) + 2 min(1,(4P_*)^K) E[f²|V].     (W_overspoiled)
```

For an actual large side-m translated cube form, if w≤m there are at least (m−w+1)^4 translated side-m cubes containing this deterministic C_j. Using the same conditional tail bound with those larger complements, then averaging yields
```
E[f² 1_(E_overspoiled)|V]
 ≤ 2 (m/(m−w+1))^4 Φ_m(f|V) + 2 min(1,(4P_*)^K) E[f²|V].
```
In the intended large-width regime w=O(log(m+1) log β) is small relative to m, so the energy coefficient stays bounded. This is one selected boundary seed and update cube at fixed V, not a bound on the arbitrary sum of all exceptional influence terms. Bad coarse data must be charged separately; the displayed bound is conditional on its explicit coarse premise. The conditional rarity estimate is from the existing adaptive reset method; the contribution is its incorporation into the separating-annulus obstruction with disjoint deterministic witness neighborhoods and a weighted penalty in the actual cube energy.

**To close F:** combine the deterministic transport estimate for pairs satisfying the annulus condition with the weighted penalty for pairs that fail it in a valid L²/cube-energy argument. Worst-case path coupling does not directly follow from (W_overspoiled), and replacing it by an equilibrium-average Hamming contraction would not suffice for concentrated tests. Also control the local coarse-curvature allowance for arbitrary coarse sectors (or change the blocking/energy inequality to avoid having to assume it). These are the remaining quantitative steps; if either cannot be closed this route is incomplete.

## Validation boundary

The independent checker enumerates 8,348 required collar rows across clipped seam-containing/perforated regions, including 7,802 frozen rows; the clipped budget cannot ignore them. An exact rational quaternion example at a boundary gives reset gain 12000008/1000001 with a nonzero clean fixed neighbor; the earlier dirty six-staple control gives gain −12. Six clipped growth arithmetic fixtures pass. An exact joint coupling of opposite-parity two-coordinate distributions has zero separate marginal TVs but Hamming cost one; sequential conditional coupling preserves both joint laws. Five exact Gaussian row precision solves confirm positive shifts and absolute sum ≤1/3, supporting the fixed-width adverse control. These test support, arithmetic, and coupling failure modes only; they are not evidence of unrestricted Wilson mixing or an independent proof of the analytic bounds. No new Lean theorem is added.

The annular extension additionally checks 526,412 exact plaquette-separator rows in seam-containing/perforated regions, 162 prior-pin band controls, exact history-dependent failure accounting with five attempted and four skipped rings, and 378 periodic disjoint dirty-witness rows plus a correlated rational conditional product and rare-concentrated-test control. These check structural premises and the penalty arithmetic, not the global conditional TV bound or a spectral gap.
