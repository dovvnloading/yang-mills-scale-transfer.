# Research contributor instructions

This repository exists to make **new, meaningful progress on an unresolved part of the four-dimensional Yang–Mills mass-gap problem**, not to accumulate Lean declarations, numerical checks, or re-derivations.

Before beginning any mathematical work:

1. Read [research/RESEARCH_POLICY.md](research/RESEARCH_POLICY.md), [research/STATUS.md](research/STATUS.md), [research/PRIOR_ART.md](research/PRIOR_ART.md), [the roadmap](research/ROADMAP.md), and [the current proof closure program](research/PROOF_PROGRAM.md).
2. State the exact unresolved obligation or falsifiable obstruction and locate its closest existing statements in current papers, formal repositories, and this repository. Inspect the actual theorem and hypotheses, not only its title, README, abstract, or proof-check result.
3. Make an admission record in `research/admissions/` before writing the derivation. Explain what is already known, the precise new delta, why it materially advances the live obstacle, and how it could fail. Do not invent novelty from an unsuccessful search.
4. If the target is already known, reuse/cite the result; do not re-prove it here as research progress. If the delta is only cosmetic, a constant tweak without relevance, another fixture, a reformulation, an isolated standard theorem, or a new assumption equivalent to the desired conclusion, stop or choose a different target. A necessary integration may be documented only when it closes a named, previously missing interface or removes an actual assumption.
5. Use one active research PR at a time by default. Finish/review, document abandonment, or obtain explicit redirection before beginning the next mathematical PR. Prefer one substantive result with reviewed hypotheses, negative controls and explicit limitations over a large number of PRs. Keep all formal proofs and exact certificates subject to the existing six-kernel Lean gate. Never weaken it, bypass it, or present a passed gate as verification of an informal theorem.

Update the admission record with the actual result and validation before submitting a PR. The automated check verifies record coverage and required fields; only substantive mathematical and source review can establish contribution and originality.
