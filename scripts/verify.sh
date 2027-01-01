#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/check_layout.py
python3 scripts/check_research_admission.py
python3 scripts/check_proof_program.py
python3 scripts/test_research_admission.py
python3 research/verify-relative-response.py research/relative-response.json YangMillsScaleTransfer/RelativeResponse.lean
python3 research/check-canonical-bridge.py
python3 research/check-nonlinear-fibre.py
python3 research/check-local-defect.py
python3 research/check-adaptive-defect.py
python3 research/check-restricted-buffered-score.py
python3 research/check-clean-collar-block-coupling.py
python3 research/check-sweep-closure-interface.py
python3 research/check-repaired-palindrome.py
python3 research/check-coarse-cap-obstruction.py
python3 research/check-frustrated-center-sector.py
python3 research/check-spectral-certificate-interface.py
python3 research/check-frustrated-ground-state.py
python3 research/check-frustrated-orientation.py
python3 research/check-joint-frustrated-sector-charge.py
python3 research/check-flux-boundary-repair.py
python3 research/check-deep-exterior-information.py
python3 research/check-deep-latent-split.py
python3 research/check-diagonal-physical-transfer.py
python3 research/check-aligned-jump-residual.py
python3 research/check-diagonal-reflection-interpolation.py
python3 research/check-off-path-dense-transport.py
python3 research/check-curvature-score-relaxation.py
python3 research/check-spacetime-curvature-score.py
lake check --paranoid
