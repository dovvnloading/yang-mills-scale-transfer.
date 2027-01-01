# Proof closure program — one active PR, one named obstruction

Pursue real missing estimates, not theorem counts. All work remains in PR #10 until its present research is reviewed and deliberately resolved. This program makes the roadmap executable; nothing here asserts that the mass gap or any unresolved hypothesis is proved.

## Immediate theorem and concrete bridge

At fixed coarse products V let μ_V be the full canonical SU(2) Wilson free-link law, and Φ_m the normalized translated cube form defined in [the sweep closure interface](sweep-closure-interface.md). Our first full theorem must yield

    ∃ C_F < ∞, ∀ admissible β,N,m, for μ_c-a.e. V, ∀ f∈L²(μ_V):
       Var_(μ_V)(f) ≤ C_F Φ_m(f|V).

Pin the admissible regime to the transfer theorem. A proof only on a locally coarse-good sector is a scoped partial theorem, not F. Essential uniformity in V matters because a test can concentrate on a rare coarse sector.

- Conditional annular transport and its overspoiled-band weighted penalty are analytic candidates: success screens influence; the penalty charges local exceptional energy under explicit coarse hypotheses.
- An explicit 16-offset balanced shifted repair cover with at most 81 colors per partition gives a candidate stationary sweep S_σ and a containing-cell guarantee for padded local repairs; the geometric coverage alone is not temporal accounting. The [normalized comparison](sweep-closure-interface.md) yields its loss D(f) ≤ 64t Φ_m(f|V), with t partitions. It uses known projection and tensorization facts.
- **Original F-SWEEP route:** demonstrate the actual L² estimate E_σ ||S_σ f||² ≤ (1−γ+θ)||f||² + A D(f) for all centered tests, with γ−θ>0 and bounded t,A. It would yield C_F≤64t(1+A)/(γ−θ) in its exact sector. Neither conditional TV nor the weighted penalty by itself establishes this estimate.
- **Candidate alternative F-LAYOUT/F-SWEEP:** [repaired palindromic heat baths](repaired-palindrome.md) give a temporal shrinking-ball and increasing-threshold cleanliness argument from arbitrary fine states; then a reversible worst-case contraction and target-width group comparison yield a handwritten candidate F_good on globally locally coarse-good V, in the stated width regime. Validate the exact analytic inputs and the complete coupling. No proof obligation is formally closed.
- **Active mathematical target F-COARSE:** eliminate or explicitly pay for rough coarse sectors. The [coarse-cap stop test](coarse-cap-obstruction.md) shows that on the actual fresh law the all-tails condition of F_good has vanishing mass at log N≫√β, with a diverging lower count of packed violating plaquettes. A new gauge alone cannot remove true coarse curvature. Do not pursue a global high-probability cutoff; require genuine rough-sector control or local defect energy accounting. The [explicit frustrated center sector](frustrated-center-sector.md) has a uniform extensive energy advantage for a noncentral trial over all central lifts; the actual conditional law consequently places positive density of links away from either center, including on positive-mass nearby sectors. This supplies concrete rough-sector observables for a spectral test, not a low Rayleigh quotient. An update moving only free links cannot change V. If a counterexample rules out sector-uniform F, revise the blocking or derive a different split with a summable coarse loss; do not ignore the sector.

## Ordered work packages and closure gate

The [obligation ledger](proof-obligations.json) records state. Analytic candidate means handwritten, with scoped evidence, not reviewed or kernel-verified. A mathematical target closes only with a theorem about the intended measure whose hypotheses have actually been discharged.

| Work package | Exact deliverable | Main falsification / stop test |
|---|---|---|
| F-LAYOUT (candidate) | Use the 16-offset balanced repair cover; prove temporal order, conditional membership and overlap with uniform bound. Identify last collar refresh, sigma algebra and later overwritten links. | Reject if a later update destroys cleanliness without accounting for it, or a repair samples halo then restores old links by fiat. |
| F-SWEEP (candidate on coarse-good V) | Verify repaired reversible macro contraction with actual local estimates and normalized group comparison, or prove original dissipative inequality. | Reject warm-start/average contraction alone, rare-test omission or N/m or block-count loss. |
| F-COARSE (active) | Extend to almost every V with uniform constants, or falsify F and revise blocking/split. Test frustrated plaquettes, nontrivial holonomy and rough structured backgrounds. | Low Rayleigh quotients of actual conditional cube forms on positive-marginal-mass coarse neighborhoods can refute F. A discrete surrogate or single measure-zero sector cannot. |
| F | Full normalized target on the unrestricted law. | No cutoff, exceptional penalty, hidden dynamics or unresolved sector. |
| X | Full buffered coarse-exterior information for arbitrary L² coarse tests, with summable loss. | Chart-label disclosure and concentrated rough-sector coarse tests must be covered. |
| D | Direct collective discarded-response bound in common actual fibre coordinates; surface overlap and summable contribution. | Individual small predictions can add extensively; charts cannot be treated as one common gradient law. |
| SPLIT | Actual fresh-Wilson one-step transfer with acceptable losses, or rigorous equivalent sufficient inequality. | No abstract implication with remaining assumptions. |
| EFFECTIVE | Control actual recursively induced laws, block maps and effective action; bounded fibre constants and summable product. | Fresh Wilson law is not the nonlocal induced law. |
| COARSE-START | Uniform terminal gap on the required trajectory. | A finite-volume gap or unrelated strong-coupling trajectory is insufficient. |
| PHYSICAL | Nontrivial continuum construction, observable/Hamiltonian correspondence, positive gap in physical units. | Conditional theorem or auxiliary/finite lattice gap is not the Clay problem. |

## Research strategy for F-SWEEP

1. Audit the repaired-palindrome candidate: the initially covered region must retain the local reset premise on later boundaries, every layer must preserve the actual law, and the medium-to-target group comparison must be normalized. This is the current promising route for the fine-state problem. The proof is handwritten, not kernel-certified.
2. Alternative route if needed: prove the LOCAL-ERROR estimate in the sweep note, charging exceptional influence to orthogonal conditional cell increments of intermediate functions, then the finite-layer sweep dissipation estimate. Locate deterministic repair updates for annular witnesses and use eligible coupling/conditional projection comparison to bound residual dependence. Charge **intermediate** functions to their real layer losses (the telescoping D), not uncontrolled copies of Φ_m(f_i).
3. Derive overlap/time ordering first; test the opposite order and whether later updates overwrite clean fields. Each factor must have the original stationary law. Use uniform conditional tail estimates on the complement of deterministic containing repairs, not a global calm event. If only a whole-lattice union is available, stop this route.
4. Secondary route, same target: a restriction/projection decomposition theorem only if the restriction and label-chain energy comparison can be proved on local overlapping regions ([Madras and Randall](https://randall.math.gatech.edu/r-factor.pdf)). Alternatively a weighted transport metric with contraction proportional to arbitrarily small changes and a valid L² implication. The massive-Gaussian fixed-width Hamming example rules out relying on exponential decay alone.
5. Falsification is part of proof work: use exact finite controls to challenge the proposed implication, not count tests as progress. For rough V, seek a true conditional-fibre bottleneck and show persistence on a positive-measure coarse neighborhood before changing F. Numerical spectra locate candidates only.

## Formalization track: actual Lean mathematics, no proxy closure

The existing Lean 4.37.0 library has finite combinatorial and arithmetic certificates, not the real conditional Wilson measure or L² operator development. Reuse known probability foundations; do not count re-proving them as a contribution.

1. **Dependency validation.** Official Mathlib [v4.37.0 at b19a33db3379b26e9dd8e640ee93c4f0548fca0a](https://github.com/leanprover-community/mathlib4/tree/b19a33db3379b26e9dd8e640ee93c4f0548fca0a) has a matching toolchain. In an isolated disposable project pin that revision and manifest. Import only needed modules, exercise full six-kernel lake check --paranoid and the existing negative controls; record time, memory and dependency closure. [Official lean-action guidance](https://github.com/leanprover/lean-action) warns of runner memory pressure with Mathlib. Resolve resources or validate a trusted export with the same kernels; no weaker gate, sandbox bypass or silent upgrade. The dependency and source APIs are verified, not built/admitted yet.
2. **Actual law and fields.** Add only checked definitions and proofs, in this order:
   - WilsonMeasure.lean: actual compact unit-quaternion SU(2) state space, periodic lattice, Haar product probability, exact Wilson action and normalized positive density; canonical tree/straight-pivot coordinates and measure equivalence/disintegration. No opaque proposition standing for the law.
   - FibreHeatBath.lean: real L² of that law, centered space, exterior sigma algebra, actual heat-bath projection. Reuse [pinned CondexpL2](https://github.com/leanprover-community/mathlib4/blob/v4.37.0/Mathlib/MeasureTheory/Function/ConditionalExpectation/CondexpL2.lean) (MeasureTheory.condExpL2) and [pinned CondDistrib](https://github.com/leanprover-community/mathlib4/blob/v4.37.0/Mathlib/Probability/Kernel/CondDistrib.lean) (ProbabilityTheory.condDistrib). Prove normalized heat bath, reversibility and a.e. conditional identities.
   - SweepComparison.lean: actual conditional projection composition, factorization of colors, translated normalization and the needed instance of the known Gao inequality. An adapter conditional on SweepDissipation does not prove that predicate.
   - AnnularTransport.lean / DirtyBandEnergy.lean: prove clipped reset, mixed score/weighted covariance, conditional joint separator sampling and disjoint-witness bounds on actual kernels, with analytic and boundary integration hypotheses discharged. Cite known theorems where possible and formalize their verified application.
   - RepairedPalindrome.lean: actual finite repair and reversible macro dynamics, temporal local tails, worst-case Hamming contraction, normalized group comparison and resulting scoped theorem. Review every assumption of the local inputs before using it.
   - FibreClosure.lean: actual SweepDissipation, arbitrary coarse-sector result, final fibreUniformVariance theorem with uniform constants and correct quantifiers. Inspect the elaborated statement and dependency axioms. No unproved assumption equivalent to F.
3. **Next modules.** Use [pinned Posterior](https://github.com/leanprover-community/mathlib4/blob/v4.37.0/Mathlib/Probability/Kernel/Posterior.lean) and [pinned kernel invariance](https://github.com/leanprover-community/mathlib4/blob/v4.37.0/Mathlib/Probability/Kernel/Invariance.lean) for exterior/posterior operators; formalize the collective response and split only on the intended measures. Freeze exact trusted theorem statements separately for lake comparator --paranoid, and verify full dependency closure. Do not call conditional statements physical gap.

A draft statement or a Lean structure assuming F is not a proof. Unfinished targets stay in the ledger, not as axiom, sorry or relaxed proof gate. This track supplies precisely the analytic proof's formal ingredients; no parallel PR.

## Closure and reporting

Every obligation records its object, quantifiers, scale/volume regime, dependencies, theorem evidence and falsification condition. The ledger checker catches metadata/status inconsistencies; it cannot judge mathematical correctness or whether a Lean theorem proves the intended statement. Only exact statement review plus the full proof gate closes an obligation. Do not count declarations or test numbers as progress; report the new inequality, limitations and exact next gap.
