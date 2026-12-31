#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/check_layout.py
python3 research/verify-relative-response.py research/relative-response.json YangMillsScaleTransfer/RelativeResponse.lean
lake check --paranoid
