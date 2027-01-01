# Yang–Mills Scale Transfer

Research infrastructure for rigorous multiscale investigations of the four-dimensional Yang–Mills mass gap. **No proof of the mass gap is claimed.**

[Research status and verification boundaries](research/STATUS.md) distinguishes finite Lean proofs, exact executable certificates, numerical diagnostics, and unformalized analytic research. The latter remain explicitly research drafts even when archived on `main`.

## Research admission

Read [AGENTS.md](AGENTS.md), [research policy](research/RESEARCH_POLICY.md), the [prior-art map](research/PRIOR_ART.md), and [roadmap](research/ROADMAP.md) before deriving new mathematical results. New research artifacts require a fresh admission record mapped to their exact contents, with the intended contribution and limitations described. CI enforces record coverage, not novelty itself.

## Proof acceptance policy

- Lean is pinned to a released toolchain. `lake check --paranoid` builds, exports and independently rechecks the library through the bundled kernels, accepting only the standard Lean axioms.
- All project Lean files belong to the `YangMillsScaleTransfer` library; recursive globs include unimported submodules. The layout check rejects Lean files outside that library and precompiled proof artifacts.
- CI runs on every push and pull request, without path filters. The required check should be **Lean proof gate** on protected `main`, with pull requests required, strict status checks, no administrator bypass, and force pushes disabled.
- Disposable positive/negative fixtures test a valid theorem, an unimported module containing a proof placeholder, a custom axiom, and a type-invalid proof.
- A green check verifies the formal declarations as written and the required executable checks. It does not validate the handwritten probability or spectral arguments, certify the numerical diagnostics as mathematical bounds, or establish the Clay problem.
- Research notes are accepted into the repository as clearly labeled drafts with explicit assumptions and known gaps. Only the statements actually checked by Lean are designated formal proofs. No independent mathematical review is implied by merging a research draft.

## Local verification

Install [elan](https://github.com/leanprover/elan) and Python 3.11+ on Linux (or WSL2), with bubblewrap and user namespaces enabled. From the repository root:

```sh
bash scripts/verify.sh
bash scripts/test_gate.sh
git config core.hooksPath .githooks
```

The optional local pre-commit hook checks the staged snapshot, not unstaged edits. Git hooks are local and can be bypassed; the GitHub protected-branch check is the authoritative gate. Never bypass a failed check or weaken the verification configuration to accept a proof.

The initial theorem is a proof-pipeline smoke test only. Keep conjectures and exploratory notes clearly marked as such; do not insert assumed axioms or unfinished proofs in the accepted library.

Code and formalizations are licensed under Apache 2.0 (see LICENSE).

## Research notes (analytic drafts unless stated otherwise)

- [Exterior leakage: first four-dimensional control](research/exterior-leakage.md) (finite Lean certificate, handwritten analysis, and separate free-field diagnostic).

- [Nonperturbative conditional Wilson variance](research/conditional-variance.md) (finite Lean certificate, handwritten single-link probability argument, separate numerical diagnostic).
- [Matching variance scale on a growing dyadic torus](research/weak-variance-window.md) (partition comparison and reflected real trace-deficit sources; explicit boundary correction).
- [Relative-cube weak-coupling leakage test](research/local-weak-leakage.md) (candidate handwritten relative Laplace argument and exact rational response certificate).
- [Buffered energy transfer and linearized fibre coercivity](research/buffered-transfer.md) (exact path geometry, handwritten buffered split and Gaussian fibre controls).
- [Nonlinear Wilson fibre coercivity with explicit bad-field defect](research/nonlinear-fibre.md) (finite certificate and draft analytic restricted and defective bounds).
- [Local exceptional-region energy and weighted defect](research/local-defect.md) (global-cap obstruction, collared region estimates and precise negative control).
- [Adaptive block growth and boundary-uniform excess-field tail](research/adaptive-defect.md) (local reset estimate, shell selection, conditional bound and protected-core TV comparison).

## Contribution attribution

For substantive Codex-assisted commits, include the GitHub co-author trailer `Co-authored-by: Codex <codex@openai.com>`; preserve it when squashing the corresponding pull request. Credit actual contributions only. This does not confer repository access or imply independent mathematical review.

The live [proof closure program](research/PROOF_PROGRAM.md) and [obligation ledger](research/proof-obligations.json) distinguish analytic candidates from formally closed results. The ledger checks metadata consistency, not mathematical truth.
