# The all-tails coarse curvature premise cannot be a global high-probability cutoff

Status: analytic stop test for F-COARSE on the **actual fresh** straight-blocked SU(2) Wilson measure. The [repaired palindrome](repaired-palindrome.md) is a scoped candidate at fixed, controlled V; this note does not invalidate that candidate. It rules out trying to replace its all-tails coarse hypothesis with a single globally likely event uniformly in large volume.

## 1. The actual event

Let fine torus side N be even, N≥4; let μ be the raw fresh Wilson probability with weight exp(−βΣ_p(1−Re P_p)) against product Haar, and μ_c the pushforward by straight length-two coarse products. Use chordal distance d on unit quaternions. Set a0=β^(−1/4) and r=a0/20, with r≤1/10.

In buffered-transfer §2, the actual canonical reference lift has the coarse crossing link V on odd longitudinal parity and identity on even longitudinal parity. For any coarse i,j plaquette at even anchor x, the fine plaquette at x+e_i+e_j (odd/odd in that plane) has exactly the coarse plaquette holonomy in the reference lift: its crossing i and j links at the adjacent coarse anchors give the four coarse factors. The starting positive i and j links there are free (crossing links with nonzero transverse parity, neither tree links nor straight pivots). That fine reference face is incident to a free link, hence included in the incident-plaquette part of the adaptive budget C at its tail. The all-tails condition of repaired-palindrome §1 therefore implies
```
G := {every coarse plaquette satisfies d(P_c,1)≤r}.
```
We bound μ_c(G) from above under the actual induced coarse marginal, never by assuming a coarse Wilson action.

## 2. A uniform raw conditional lower tail

Fix a straight coarse plaquette, whose raw fine perimeter is eight distinct links. Hold all raw links except one perimeter link u fixed. Its conditional density with respect to Haar on the unit 3-sphere is proportional to exp(β⟨s,u⟩), with ||s||≤6 because the six incident plaquettes each give a unit-quaternion staple term. This is the usual Wilson one-link conditional (see [Kiskis, Narayanan and Neuberger](https://arxiv.org/pdf/hep-lat/0308033#page=3), local action); the explicit quaternion form follows since left/right multiplication and inversion are real orthogonal maps and normalized trace is the real coordinate. The coarse holonomy is A u^(±1) B for fixed group factors, also a chordal isometry. The coarse-good condition at this plaquette is thus one cap of radius r about a unit quaternion t.

Put v=s/||s||, arbitrary unit v if s=0. Along any great circle through v take the two points angular distance ±3r from v. Their chordal separation 2 sin(3r)>3r, so at least one has distance >3r/2 from t. Its chordal ball of radius r/2 lies outside the good cap and within 4r of v. On this entire ball the exponent loses at most β||s|| (4r)^2/2≤48βr² relative to its maximum, because ⟨v,u⟩=1−d(v,u)^2/2. The partition function is at most the maximum unnormalized density (Haar mass one).

A chordal r/2 ball contains an angular r/2 ball, whose Haar mass is (2/π)∫_0^(r/2) sin²θ dθ≥ r³/(3π³)≥r³/100; use sin θ≥2θ/π for θ≤π/2. Therefore for any fixed exterior of that raw fine link,
```
Pr(d(P_c,1)>r | all other raw fine links) ≥ pβ
pβ = (r³/100) exp(−48βr²).                           (CAP)
```
The bound is uniform even under maximally rough exterior or cancellation of staples. It is a lower bound (not a concentration upper bound), exponentially small as β→∞.

## 3. Packed violations, including conditional count bounds

Choose coarse plaquettes of one orientation, anchors at fine sites with all four coordinates in {0,4,...,4(floor(N/4)−1)}. Their oriented positive fine-link perimeters are disjoint, with no wrap within the chosen perimeter. There are K=floor(N/4)^4 of them. Let B_i indicate violation of the radius-r condition, designate one raw perimeter link of each. For any i, all other selected indicators are measurable with respect to the complement of that designated link. Thus (CAP) can be iterated even with arbitrary prior revealed indicators. More generally, for any t≥0,
```
E exp(−t Σ_i B_i) ≤ [1−pβ(1−exp(−t))]^K.
```
Indeed each conditional factor for the chosen link is ≤1−pβ(1−e^(−t)), before the tower step removes it. This uses neither mutual independence nor conditional independence of coarse plaquettes. It also holds given any deterministic raw exterior not revealing designated links, by the same tower argument. Taking t→∞ gives μ_c(G)≤(1−pβ)^K≤exp(−Kpβ). Taking t=log 2 and Markov's inequality gives the stronger count statement
```
Pr(Σ_i B_i ≤ Kpβ/2) ≤ exp(−Kpβ(1−log 2)/2) ≤ exp(−Kpβ/8).
```
For r=β^(−1/4)/20,
```
pβ = β^(−3/4)/(800000) · exp(−(3/25)√β).
```
Consequently Kpβ tends to infinity whenever log N/√β→∞ (in particular N≥exp(cβ) for fixed c>0) or at fixed sufficiently large β as N→∞. In these regimes the all-tails curvature condition has vanishing probability, and the number of packed violators typically exceeds a diverging lower bound. This does not say that a positive fraction independent of β is rough, nor that local windows lack favorable coarse data.

## 4. A reference lift or gauge cannot erase curvature

For any fine reference lift with the same coarse products, the coarse perimeter holonomy is a product of four fine plaquette holonomies transported to a common corner. One way to verify the nonabelian ordering is to first compose each two-face row, conjugating the right face by the bottom edge of the left face, then compose the bottom row with the top row transported along the bottom row's left vertical edge. Interior edge words cancel exactly. Bi-invariance of chordal distance and the triangle and Cauchy–Schwarz inequalities imply
```
Σ_(p in the 2×2 face) d(P_p,1)^2 ≥ d(P_c,1)^2/4.
```
This is a lower bound on actual curvature, not on coordinate distance in a specific gauge. A different reference might distribute curvature or center at a different local minimizer. It cannot make real coarse curvature arbitrarily small while preserving those products.

## 5. Research consequence and limit

Previously known off-fine-chart mass bounds such as [Bhattacharjee et al. v7, Theorem 529](https://hexagonmath.org/pdf/2610.00341v7#page=294) are a different event. Here the obstacle is specifically the all-tails coarse premise of our candidate, on its true induced coarse marginal. Even a better probability estimate for that globally defined premise cannot make it overwhelmingly likely uniformly in volume. Moreover, conditioning on a high-probability coarse-good event would not suffice for all-L² F in the first place (coarse-measurable indicators can localize tests).

The next work must therefore either establish a genuine rough-sector conditional estimate, find a certified sequence of low Rayleigh quotients of the actual fixed-V form (with the continuity argument of sweep-closure-interface), or construct local bad-label energy accounting in the joint original split. If using a joint split, verify precisely which coarse variables the repair changes and pay against the original cube energy with a summable transfer loss, rather than a normalized global probability. (CAP) supplies a necessary failure test for any proposed global cutoff, not an upper bound that would pay those local defects. No conditional fibre gap, gauge-invariant spectral bottleneck, or recursively induced law conclusion follows.
