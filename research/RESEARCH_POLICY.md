# Research admission and contribution policy

**Effective 2026-12-31.** This policy applies to new and materially revised mathematical work. Existing research drafts are not retroactively endorsed; their status remains the one recorded in STATUS.md.

## Working sequence

Maintain [ROADMAP.md](ROADMAP.md) and use one active mathematical PR at a time, unless the maintainer explicitly requests parallel independent work. Policy and research may share an integration PR where the admission test applies to that research. Do not stack new mathematical drafts merely to avoid waiting for review or CI.

## The rule

No research contribution is admitted merely because it is possible to state it in Lean, check a numerical example, make a plausible argument, or reproduce a theorem from a paper. The aim is to remove a real unresolved mathematical obligation, or rule out a route in a way that materially redirects work. A checked proof must be about the intended mathematics, with no hidden assumptions or surrogate model substituted for the object of interest.

### Before deriving or coding

- Freeze the precise proposed statement: objects, quantifiers, scale/volume regime, hypotheses, and conclusion. Identify its upstream/downstream dependency in the live mass-gap route. Distinguish a fresh Wilson law, a restricted or auxiliary law, an actual pushed-forward law, and the physical Hamiltonian.
- Search current primary papers, formal repositories, preprint versions and this repository. Read the closest theorem/proposition and dependency hypotheses. Record exact version, locator or commit path, and a substantive comparison. Check for both prior solutions and no-go results. If a source cannot be checked, label the limitation; do not claim absence of prior art.
- Decide whether the work is a **new estimate**, **obstruction**, **necessary integration**, or **validation of a live obligation**. The latter two categories are not labels for routine reproduction: explain which missing interface or consequential failure the work resolves. A standard result should be cited and reused, not independently formalized or counted as progress, unless its application to a genuinely missing target requires a small verified adapter.
- State what changes if the proposed result succeeds and what would falsify it or make it noncontributory. Formulate at least one adverse/negative control that probes the actual statement.
- Create an admission record with status `proposal` before deriving work; if the closest result already implies the target, abandon or replace the proposal. Move the status to `review_ready` only after performing the validation and documenting its limitations.

### Before proposing a merge

- Verify the proposed theorem is not weaker, vacuous or circular relative to its named obligation. Check rare-sector concentration, volume/scale factors, boundary conditions, limiting order, gauge invariance, and correspondence with the intended law where relevant.
- Audit the exact Lean statements, not just their names. For every key claim mark what the kernel actually proves, what external hypotheses are used, and what remains handwritten. Exact executable certificates and floating-point diagnostics are separately identified. A small example cannot justify a volume-uniform estimate.
- Preserve failures that change the research direction. Never promote a parameter tweak, stronger-looking constant, unrelated formal statement, proof count, green CI, or simulation alone into a breakthrough.
- Update the prior-art comparison if a new relevant result was published during the work. Do not call any result novel or unprecedented without a defensible literature comparison and independent mathematical review.
- For a substantially changed theorem, update the admission record and re-run the gate. A prior accepted record is not a blanket authorization for new claims.

## Mechanical enforcement

Every PR that changes mathematical source or a research artifact must add or update a JSON record in `research/admissions/` for that change. Use one record per substantive research unit, with the following fields:

- `id`: file stem, stable unique identifier.
- `status`: `proposal` while exploring, `review_ready` in a merge candidate.
- `kind`: `new_estimate`, `obstruction`, `necessary_integration`, or `validation_of_live_obligation`.
- `paths`: exact repository-relative affected paths (no glob patterns).
- `artifact_sha256`: map of those paths to their current SHA-256 of exact bytes (or `deleted` for a deletion). Populate at review time; proposals can leave this map empty.
- `target`: precise theorem/obstruction attempted, including assumptions.
- `existing_repo_check`: existing results checked and why they do not close the target.
- `prior_art`: at least two primary sources with `url`, `locator` (version and theorem/path), `known`, and `delta`. If the relevant landscape has fewer than two accessible primary sources, state why in the record and use a second appropriate source for the method or boundary; do not invent sources.
- `advance`: specifically what live obligation is reduced or closed.
- `falsification`: what would render the proposed result wrong, vacuous, known, or irrelevant.
- `validation`: actual checks and what they establish.
- `limitations`: explicit outstanding hypotheses and what is not proved.

The gate validates field presence, types, record coverage, exact artifact digests and freshness relative to the PR base. It does **not** evaluate literary novelty, mathematical relevance, or the truth of a citation. Those remain substantive responsibilities of the author and reviewer. Approval of an admission record is not acceptance of a proof. Policy, status index, roadmap and prior-art bibliography updates are excluded from research-artifact coverage but are still reviewed and subject to the ordinary gate.

A new claim must have an updated record even if files or lemmas already existed. It is not enough to cite a paper after the work is done. The commit history and record are intended to make the decision traceable.
