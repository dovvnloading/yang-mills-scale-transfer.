# An unrestricted fine-field variance bound on controlled coarse sectors: repaired palindromic heat baths

Status: **candidate analytic theorem on explicitly controlled coarse data**, with exact finite structural controls. This is an alternative to representing all exceptional terms by paired residuals in [sweep-closure-interface](sweep-closure-interface.md). It aims to prove an actual reversible all-L² contraction at fixed such V, without conditioning fine states to be calm, and without a global rare-event union. It does not prove the uniform essential-in-V hypothesis F.

## 1. Statement and inputs

Use the unrestricted fresh canonical Wilson law μ_V, its free-link tail cube form Φ_m, and same reference R(V) as in buffered-transfer §6. Take β large. Fix an integer b with
```
(log β)^6 ≤ b ≤ ceil(β),     16b ≤ m ≤ N.
```
All logarithms without a subscript are natural. The torus has even side N. Constants below are absolute (huge) and the result is asymptotic. We aim at
```
Var_(μ_V)(f) ≤ 2048·1377 Φ_m(f|V)       for every f in L²(μ_V).  (F_good)
```

The coarse restriction is crucial. Set a0=β^(−1/4), J0=4800(128+8 ceil(log₂(1/a0))), D=2J0+2. At **every** tail x require the reference curvature sum C_(A_J0(x))≤a0²/400, for the *unclipped* adaptive region of radius 2J0 with the path/incident plaquettes of adaptive-defect §1. For large β, all smaller growth sets used below inherit this budget. The condition is imposed on fixed V, not on the initial or equilibrium fine variables. It includes no global union estimate on V and may be restrictive. Do not infer it from a coarse-marginal average, or a different smaller-radius coarse condition.

Inputs are the prior [clipped reset](clean-collar-block-coupling.md) §2, conditioned arbitrary-set chart mixed scores §3 and the exact range-two tail support for adaptive resets. We reuse established path coupling ([Weitz](https://web.stanford.edu/~montanar/TEACHING/Stat375/papers/weitz1.pdf), Thm 2.7) and projection comparison ([Gao](https://arxiv.org/abs/1410.5688), Thm 1). The needed integration is the time-ordered clean repair, actual reversible worst-case coupling, and comparison across widths. No new general coupling theorem is claimed. Burn-in followed by path coupling is already a known technique (Hayes and Vigoda, [Non-Markovian Coupling for Randomly Sampling Colorings](https://faculty.cc.gatech.edu/~vigoda/NonMarkovian.pdf), §§5–6); here the preparatory dynamics is an input-independent fixed number of real Wilson layers, and its local failure budget and finite propagation are used in a reversible macro-kernel. Bhattacharjee et al. v7 Theorem 118 and Remark 123 supply fibre variance in the strong-coupling single-link-influence range; the present scope is large beta and fixed controlled V, not a claim of uniform F.

## 2. The actual reversible kernel

Put L_s=16·81=1296, L_b=81, L=L_s+2L_b=1458. Let
```
A=(L+2)D,           w=16(A+1).
```
For β sufficiently large w≤b. Use balanced partitions of side at most w, q_w=ceil(N/w) intervals per axis, colored in at most 81 layers as in sweep-closure-interface §2. The sixteen relative offsets from its balanced cover, with shared global uniform shift, give a deterministic containing cell for every padded radius-A ball. Let A_1,...,A_(L_s) be the corresponding actual color-union heat baths in a fixed order, padding missing colors by identity. Distinct same-color cells are at tail distance greater than two: a nonempty intervening balanced interval has length at least floor(w/2), large in this regime. So even the two-tail reset collars do not encounter another simultaneously updated cell. All cells of a layer have their true Gibbs conditional laws and are conditionally independent.

Independently pick a uniform translation of one balanced partition of width at most b, with heat baths B_1,...,B_(L_b). Perform the palindrome
```
A_1 ... A_(L_s) B_1 ... B_(L_b) B_(L_b) ... B_1 A_(L_s) ... A_1.
```
Every factor is a genuine orthogonal conditional-expectation operator; no restriction, rejection of dirty configurations, or redraw followed by restoration. Each palindrome is positive self-adjoint and μ_V-stationary. Averaging the independent shifts gives the positive reversible Markov operator K. All randomness is part of the kernel, independent of input state. On a pair of inputs, use the same shifts.

In a color layer, cells having identical frozen incident data in two copies can be drawn identically, even if their old interiors differed. Couple other cells by any valid coupling of their two full conditional laws. In particular, any disagreement can propagate by at most w+1 in a repair layer and b+1 in a medium layer (local range-one Wilson interactions). This gives a deterministic finite propagation bound even if every attempted refined coupling fails.

## 3. Temporal cleanliness without stationarity or a whole-lattice union

For forward repair and both medium sweeps, index layers i=1,...,L. Set a_i=β^(−1/4+i/(8(L+1))). Thus a_i/a_(i−1)→∞ as β→∞ (fixed L), all a_i→0, and β a_i²≥√β. The clipped growth scales J_i≤J0, collar support within D, and M_i≤4(4J0+5)^4. For all sufficiently large β,
```
M_i a_(i−1)^2 ≤ a_i²/4800,    a_i≤δ/32,
q_i≤ q_* := exp(−√β/320).
```
The first inequality follows since a_i/a_(i−1) grows as a positive power of β whereas M_i grows polylogarithmically. The last follows from the entropy factor in clipped reset §2, uniformly over this fixed finite family. The coarse budget of §1 applies at all these thresholds.

Fix any tail x, any initial fine configuration, and every realization of the shifts. Choose (deterministically from x and the repair geometry) a repair layer i_* whose cell contains the radius-A ball about x away from its boundary. Existence follows by the sixteen balanced offsets: min interval length ℓ≥floor(w/2), d=floor(ℓ/2), 2A<d. At time i_* all seeds in the radius-(L+1)D ball about x have their full adaptive collar inside that cell. The clipped bound with frozen exterior contribution zero therefore makes every such seed link ≤a_(i_*) with conditional failure probability at most q_* per tail, regardless of the entire prior fine state. Union only over this ball, which has O((log β)^4) tails.

For each following forward repair or medium layer, shrink the protected ball by D and increase threshold from a_(i−1) to a_i. On the previous protected event, a seed in the smaller ball either is not updated (and retains its bound), or is in a real updated cell. Its required frozen exterior collar lies in the previous larger ball and is bounded by M_i a_(i−1)^2. These links are not in another simultaneously updated cell because of the >2 separation. Conditional on the actual pre-layer state, apply clipped reset at threshold a_i within the actual cell, using its true heat bath. The conditional probability of a violating seed is ≤q_*. A union bound across the protected ball at each of at most L layers costs at most L(2A+1)^4 q_*. Since the ball shrinks at most L times, x remains in it until the end of the second medium sweep.

In particular, writing X_i for the genuine state at time i, we have uniformly in all shifts, x, and **every initial fine state**, for L_s≤i≤L:
```
Pr(some free link at x in X_i has deviation > a_i)
 ≤ p_* = L(2A+1)^4 q_*.                             (CLEAN)
```
The proof does not condition on a later coupling success or on a global event. It applies marginally to either coupled trajectory regardless of the pair coupling. At any later layer, we may take a union over a polynomial-sized deterministic region and the finite number of times to bound probability of failure there, from the original arbitrary fine inputs. No cost proportional to N is involved. The finite increasing threshold sequence and shrinking protected balls are what prevent a later boundary refresh from destroying the guarantee; the sixteen-cover alone does not do this.

## 4. A worst-case coupling of the actual kernel

Start from two arbitrary fine assignments differing at a single free link of tail j. This is the test required for Hamming path coupling on the entire product state space. During the initial repair layers use the finite propagation rule. At their end all discrepancies lie within R0=L_s(w+1)=O(log β) of j, deterministically. Couple identically after coalescence.

**Interior shift.** If the balanced medium partition has a cell containing this ball with an extra one-tail margin, only that cell can see a disagreement. Its exterior agrees, so its update coalesces the pair regardless of all fine field values. Other cells before it cannot spread a disagreement. For a uniform shift, each coordinate has at most q_b(2R0+3) placements that fail the margin, where q_b=ceil(N/b); by the coordinate union, the probability of not having such a cell is at most 8(2R0+3)/b. This is a shift probability, not a conditional probability of a good fine-state event.

**Boundary shift.** For the two medium sweeps let h=ceil(20000 log β)+4. Suppose before any medium layer all discrepancies are within R of j, starting R=R0 and increasing by h per successful layer. Consider a medium cell whose incident exterior data differ. Its entire two-tail frozen collar is contained in the deterministic ball about j of radius
```
T=2 L_s(w+1)+2 L_b(b+1)+D+4b+10=O(β).
```
This radius also covers every possibly affected cell by deterministic support propagation even if some earlier coupling failed. By (CLEAN), for the two marginal paths and all pre-medium times the probability of any bound a_(i−1) failing in this deterministic ball is at most 2(2 L_b)(2T+1)^4 p_*. This is o(β^(−k)) for every fixed k. We do not condition the tail bound on a pair history. On the current pair of actual states when this local clean condition holds, each affected cell has frozen collar cost ≤M_i a_(i−1)^2 and reference curvature budget as in §3. Therefore its full actual update law is within b^4 q_* in TV of the a_i common restricted chart, for each copy, by local clipped reset §2. This applies even at the edge of the cell.

Compare the two chart-restricted laws by the farthest-first conditional marginal coupling from clean-collar §3. There may now be a cluster of different frozen links, not just one. Interpolate all of them in the common chart; their tails are within R of j. For a free coordinate at radial distance ρ>R+h, the direct mixed derivative vanishes and the two score support sets are separated by at least ρ−R−2>h−2. The directional score gradient bound is now 24β·4a_i sqrt(M_Δ) by the row/column bound for mixed blocks, where M_Δ is the number of differing frozen links. The other directional score is bounded by 24β. The existing conditional covariance calculation on arbitrary common pinned slices and chart diameter ≤4a_i then bound the oscillation of the normalized conditional log density ratio by
```
1474560 β a_i² sqrt(M_Δ) exp(−(h−2)/400).
```
The resulting TV is at most twice this bound, capped at one. This holds at every prior common pinned slice, so couple all coordinates with ρ>R+h before any nearer coordinate. A union over at most 4b⁴ such far reveals controls the probability of the first far mismatch, conditionally on the actual pre-layer pair and on the charts. Couple the remaining near variables arbitrarily using their exact conditional laws. Glue with the full-law/chart couplings (cost at most 2b⁴ q_* in probability that a chart draw differs from its full draw). This constructs genuine full-law endpoint marginals. Cells with identical incident exteriors use identical draws; product coupling across the conditionally independent cells in a color layer preserves the genuine joint law.

On the successful path, the new disagreements lie within R+h of j. For any actual pair still in that prescribed radius with clean collar, the conditional probability of failing this step is uniformly bounded by the above costs summed over affected cells. Even crudely there are O(β^4) affected cells, at most O(β^4) differing links, β a_i²≤β and b≤ceil β. Thus the entire conditional per-layer failure probability is O(β^8 q_* + β^11 exp(−(h−2)/400))=o(β^(−10)). The number of medium layers is fixed. On a first failure choose arbitrary valid local couplings of affected cells thereafter. Combining first-failure estimates with the unconditional local clean failure bound controls the total failure probability by o(β^(−10)), uniformly in the initial pair and the shifts. There is no union over all cells in the torus.

The last reverse repair sweep needs no cleanliness claim: it can enlarge the disagreement radius by at most L_s(w+1). Thus on the boundary-shift successful path the final Hamming cost is at most
```
H(Rf)=4(2Rf+1)^4,      Rf=2R0+2L_b h=O(log β).
```
On any failure it is at most H(T)=O(β^4) by finite propagation. Let X',Y' be the final palindrome outputs. We have proved the candidate worst-case neighbor inequality
```
E d_H(X',Y')
 ≤ [8(2R0+3)/b] H(Rf) + o(β^(−10)) H(T)
 = O((log β)^5/b)+o(1) ≤ 1/2                         (CONTRACT)
```
for all sufficiently large β, uniformly in N,m,b and the prescribed coarse-good V. The lower bound b≥(log β)^6 makes the first term tend to zero. The use of medium-width (at most polynomial beta) cells is intentional: their local chart union error is negligible, unlike a union over exponentially wide target cubes.

The kernel is reversible, and (CONTRACT) holds for every input neighbor, not equilibrium-averaged. For each bounded measurable f, use the coordinate path between arbitrary assignments to bound the Hamming Lipschitz constant of Kf by one half that of f. Integrating K^n f against the invariant law gives uniform decay of centered bounded f at rate 2^(−n), with finite prefactor depending on N and ||f||_∞. Since K is self-adjoint positive, the spectral theorem on each bounded centered test then excludes spectral mass above 1/2; bounded centered tests are dense in centered L². Hence
```
Var_(μ_V)(f) ≤ 2 <f,(I−K)f>.
```
This last implication does not require a volume-independent prefactor and is not a warm-start-to-gap inference. A nonreversible forward sweep by itself would not justify this norm conclusion; the palindrome is necessary for this argument.

## 5. The medium/kernel comparison to arbitrarily wider normalized target cubes

The following avoids a factor (m/b)^4. For any single auxiliary color layer Q_U, its cells are independently conditioned on the complement of their union U. Pick an independent uniform global translation of the sixteen balanced side-m cover partitions. Since m≥16b, for every auxiliary cell of width ≤b there is a containing target-width cell from these offsets: take any tail of the auxiliary cell as seed and use radius b, with 2b<floor(floor(N/ceil(N/m))/2). Partition the auxiliary cells into groups by one deterministic chosen containing target offset and target cell color. A group may consist of arbitrarily many auxiliary cells, but the group union U_g lies entirely in one target **color union** L_g. There are at most 16·81 groups. Conditional product tensorization over the groups gives
```
||(I−Q_U)f||² ≤ Σ_g ||(I−P_(U_g))f||² ≤ Σ_(s,c) ||(I−Q_(m,s,c))f||².
```
The first inequality uses independence of groups given U exterior; second uses nesting of their coordinate update sets. This is not the false assertion that a union energy dominates a sum of arbitrarily many individual-cell energies. No volume or width ratio occurs. Average the auxiliary target shift; (LAYER) in sweep-closure-interface for each of 16 shifts bounds the right side by 256 Φ_m. The estimate holds for every realization of the auxiliary-layer shifts and every test, without assuming anything about fine configurations.

For any fixed palindrome, write S for the appropriate half sequence of L_s+L_b=1377 factors so that its Markov operator is S* S. The Gao sequential projection comparison, summed and averaged over shifts, now gives
```
<f,(I−K)f> ≤ 4·1377·256 Φ_m(f|V).
```
Combining with the spectral gap from §4 yields (F_good) with C=2048·1377. The target width can be exponentially large; no chart event is required across a target-width cell because only auxiliary medium cells are sampled for the coupling. The grouping argument does not require regular divisibility of the torus.

## 6. What this would and would not settle

This candidate, if the local analytic inputs and the complete coupling are validated, closes the **all-fine-states / all-L²** problem on the specified coarse-good sector family. The earlier LOCAL-ERROR representation is then not needed in that regime. It does not eliminate the real coarse-data restriction: our uniform local cleaning relies on a fixed reference curvature allowance, which cannot be refreshed by any fixed-V fine heat bath. It also does not address widths too small for the stated b, recursively blocked effective laws, X, collective D, the coarse start, or continuum correspondence. No proof ledger entry is marked closed or Lean theorem claimed. An exact test of a finite coupling, including arbitrary adverse initial fine assignments, is not a derivation of the actual nonlinear Wilson tails; the handwritten proof must be reviewed.

Adverse controls: (i) last refresh can be near a boundary; the proof must preserve the shrinking prior good ball and increase the threshold, not use initial coverage alone; (ii) a later same-color cell may interfere with a two-tail reset if separated only by one site; ours explicitly requires >2 separation; (iii) an arbitrary initial disagreement can spread in the repair stage, so its deterministic radius and the medium-shift bad probability must both enter the contraction; (iv) the normalized width comparison uses conditional product groups, not summing individual errors on a product of signs. See the accompanying exact geometry and finite-kernel controls.
