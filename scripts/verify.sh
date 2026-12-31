#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/check_layout.py
python3 research/check-canonical-bridge.py
python3 research/check-nonlinear-fibre.py
python3 research/check-local-defect.py
lake check --paranoid
