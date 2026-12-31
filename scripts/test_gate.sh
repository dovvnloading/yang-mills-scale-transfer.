#!/usr/bin/env bash
# Disposable negative controls: never introduce false proofs into the library.
set -euo pipefail
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp lean-toolchain "$tmp/"
cat > "$tmp/lakefile.toml" <<'EOF'
name = "GateProbe"
defaultTargets = ["GateProbe"]
[[lean_lib]]
name = "GateProbe"
globs = ["GateProbe.*"]
EOF
cd "$tmp"
printf 'theorem valid : True := True.intro\n' > GateProbe.lean
mkdir GateProbe
lake update
lake check >positive.log 2>&1 || { cat positive.log; exit 1; }
reject() {
  local expected=$1
  if lake check >negative.log 2>&1; then
    cat negative.log
    echo "ERROR: gate accepted invalid fixture ($expected)"
    exit 1
  fi
  if ! grep -Fi "$expected" negative.log; then
    cat negative.log
    echo "ERROR: expected rejection not established ($expected)"
    exit 1
  fi
}
printf 'theorem incomplete : False := by sorry\n' > GateProbe/Unimported.lean
reject sorryAx
printf 'axiom fabricatedFact : False\ntheorem usesFabrication : False := fabricatedFact\n' > GateProbe/Unimported.lean
reject fabricatedFact
printf 'theorem invalid : False := True.intro\n' > GateProbe/Unimported.lean
reject 'type mismatch'
echo "All negative controls rejected."
