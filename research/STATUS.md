# Research status and verification boundaries

**Status at consolidation (2026-12-31):** this is a research program on the weak-coupling scale-transfer step of four-dimensional Yang–Mills. The finite checks and formal declarations are kept together with the analytic drafts so their assumptions, dependencies and counterexamples remain inspectable. The mass gap and the interacting scale-transfer inequality are **not solved**. Merging a research draft into the repository is not acceptance of its analytic assertions as a formally proved theorem or an independent peer review.

## Evidence levels

- **Lean:** the named finite geometry, count, arithmetic, path and sign declarations in the library. These are subject to the six-kernel gate and standard-axiom check. Their statements do not formalize the full probability measures, estimates, or continuum limits.
- **Exact executable certificates:** independent integer/rational arithmetic, finite path and gauge identities, and intentionally false controls. In particular the 943-row relative response residual is checked by an independent integer verifier, not wholly within Lean.
- **Numerical diagnostics:** explicitly identified quadrature, sparse matrix/Hessian and score comparisons. They are not certified extrema, Wilson-law Monte Carlo, physical spectrum computations, or rigorous rounding bounds.
- **Handwritten analytic drafts:** mathematical derivations that still require statement-level scrutiny and formalization. Any use of an analytic result below must retain its hypotheses and draft status.

## Consolidated results

The commit IDs are the original checked heads; their history remains preserved. The integration adds an explicit combined prerequisite gate and this status index.

| Source | Formal or exact ingredients | Analytic result / scope | Important open condition |
| --- | --- | --- | --- |
| [PR #2](https://github.com/dovvnloading/yang-mills-scale-transfer./pull/2) | Nine detours, oriented paths and Haar moment arithmetic | Named strong-coupling exterior leakage witness | Does not control the weak-coupling interacting split |
| [PR #3, 47b65db](https://github.com/dovvnloading/yang-mills-scale-transfer./tree/47b65dbd3449f849f7fc4a72b75d325327ae3eb8) | Single-link incidences, retained-link counts, dyadic reflection and loop reductions | Candidate Wilson variance window at growing dyadic N | Upper scale is conditional on N≥log β, not fixed N |
| [PR #4, c89f59d](https://github.com/dovvnloading/yang-mills-scale-transfer./tree/c89f59d3c764588e13967af544f318adad605698) | Relative geometry, exact 943-equation integer certificate | Candidate positive single-scale weak-coupling leakage witness via local Laplace method | Handwritten uniform relative Laplace and moment arguments; no obstruction for every blocking law |
| [PR #5, 8c32343](https://github.com/dovvnloading/yang-mills-scale-transfer./tree/8c32343ea319f13f567437111a0b9bdca78bb6cf) | Path overlap 20, arbitrary cell containment, 2,427,904 link reconstructions | Buffered projection split, additive Gaussian covariance/heat-bath estimates, exact augmented conditioning interface | Conditional response and coercivity in interacting pushed-forward laws |
| [PR #6, 6489ab8](https://github.com/dovvnloading/yang-mills-scale-transfer./tree/6489ab8f2b12e6697793c13f996f8c843868a816) | Prefix overlap 85, exact scalar constants, 6,208 quaternion jets | Restricted nonlinear Wilson fibre coercivity, gradient-localized covariance, unrestricted defective bound | Exceptional-field penalty is not absorbed; restricted estimate is not full fibre gap |
| [PR #7, b88f6da](https://github.com/dovvnloading/yang-mills-scale-transfer./tree/b88f6dac47dc363d6e3e838a40d7a0041af001b6) | Six-staple dirty-boundary witness, conditional-tail constants, exact local geometry | Global chart-box mass obstruction and locally dense collared-core weighted estimate | No full localized variance decomposition; sparse or uncleanly collared and rough coarse regions remain |
| [PR #8, e175bea](https://github.com/dovvnloading/yang-mills-scale-transfer./tree/e175bea134ef8b3c4c14bd20260ba3430f27e701) | Discrete shell growth, path locality, exact reset fixtures | Adaptive excess-field suppression and central conditional TV for arbitrary fine exterior on coarse-good neighborhoods | No arbitrary-coarse-sector bound, complete exterior influence control, or all-L² fibre inequality |

The dirty-boundary, rare-sector, and deliberately invalid-proof controls are safeguards, not incidental examples. In particular, a small unweighted bad-event probability does not bound an L² test that concentrates on it. A restricted fibre estimate and a physical Hamiltonian gap are different objects.

## Gate on the integrated branch

The combined `scripts/verify.sh` retains all checks that were mandatory on either parent branch:
1. Source-layout verification.
2. Independent exact rational relative-response residual and Lean-literal consistency.
3. Canonical gauge reconstruction and rare-sector fixture.
4. Nonlinear quaternion path/Hessian checks.
5. Local defect geometry, exact dirty-boundary and conditional weighting fixtures.
6. Adaptive reset, shell growth and conditional-score controls.
7. `lake check --paranoid` for the full imported library.

The existing Actions workflow separately runs the three deliberate invalid-proof controls in disposable projects. Optional exploratory numerical programs remain reproducible as described in their notes, but are not substituted for the exact gate. Keep these distinctions if the documentation or workflow changes.

## Next review priorities

1. Review and formalize the probability and operator identities in the analytic notes, including the common tree-transporter conditioning and the relative Laplace step.
2. Extend adaptive conditional control beyond locally coarse-good fields; seek a valid localized weighted variance decomposition, not merely convergence of field probabilities.
3. Establish the needed uniform fibre and coarse-conditional response bounds in the actual recursively pushed-forward measures, with summable scale-transfer loss.
4. Address the independent coarse-start hypothesis, continuum construction and physical spectral interpretation.

The prior unbuffered leakage witness may motivate the buffered alternative; it is not a counterexample to every scale transfer.

## Active milestone — restricted nonlinear collective response

See [roadmap](ROADMAP.md) and the [admitted candidate](restricted-buffered-collective.md): a direct exterior posterior-score estimate for a common restricted chart, deriving an all-L² collective response with collar overlap. The conditional identities and finite geometric fixtures are checked, but the general analytic argument is a research draft. The restricted law is not the unrestricted or iterated Wilson law. Prior-art checks and one-active-PR workflow are required by [research policy](RESEARCH_POLICY.md).

Same-PR review refinement: §6 of the admitted note derives a local defective X estimate on the full fresh Wilson law, with the calm window limited to a two-tail padding and the distant exterior unrestricted. Exact chart-label and normalization controls are recorded. The local weighted defect and collective chart-interface terms are not absorbed; this does not settle unrestricted X or D.

The same review applies the already-known cap estimate to the padded local window: the selected single scaled product box is eventually too rare on the illustrative doubling-scale trajectories. This is a stop condition for that box, not an obstruction to every chart decomposition or physical theory.

Same-PR step 2 refinement: [clean-collar block coupling](clean-collar-block-coupling.md) supplies a candidate unrestricted updated-block transport estimate under a clean frozen collar and local coarse-curvature budget, from clipped reset growth and conditional joint coupling. It meets the one-link erasure budget on sufficiently large moderate polylogarithmic cubes. Neither rough-collar coupling nor the actual large-cube normalization is closed.

Same-PR follow-through: §§5–6 of clean-collar block coupling replace the whole-block union correction by successive locally eligible Markov separators with skipped rough bands, even at widths with log(m+1)≤β^p. A separate weighted penalty controls overspoiled annuli on a locally coarse-good sector via disjoint update neighborhoods. The remaining F proof must combine the deterministic coupling and weighted exceptional penalty in an all-L² comparison and cover rough coarse configurations.

**Closure scaffold:** [the proof program](PROOF_PROGRAM.md) maps every required theorem and formalization dependency. [Sweep comparison](sweep-closure-interface.md) derives a normalized energy adapter and a deterministic balanced repair-cover geometry using known projection/conditional product results; the LOCAL-ERROR/SWEEP inequality and rough-coarse extension are open. The actual Mathlib proof layer is planned, not installed; all existing six-kernel checks remain unchanged.
