"""Fail closed if a Lean source could be omitted from the default library."""
from pathlib import Path
import tomllib

root = Path(__file__).resolve().parents[1]
config = tomllib.loads((root / "lakefile.toml").read_text())
name = "YangMillsScaleTransfer"
libs = config.get("lean_lib", [])
assert config.get("defaultTargets") == [name], "Unexpected default targets"
assert len(libs) == 1 and libs[0].get("name") == name, "Unexpected library"
assert libs[0].get("globs") == [name + ".*"], "All submodules must be built"
assert set(libs[0]) <= {"name", "globs"}, "Review library configuration"
assert config.keys() <= {"name", "version", "defaultTargets", "lean_lib", "require"}, "Review package configuration"
assert (root / (name + ".lean")).is_file(), "The root module is required"
for p in root.rglob("*"):
    rel = p.relative_to(root)
    if rel.parts[0] in {".git", ".lake"}:
        continue
    if p.is_symlink():
        raise SystemExit(f"Symlink not allowed: {rel}")
    if p.name.endswith((".olean", ".ilean", ".olean.private", ".olean.server")):
        raise SystemExit(f"Compiled proof artifacts not allowed: {rel}")
    if p.suffix == ".lean":
        if str(rel) != name + ".lean" and (len(rel.parts) < 2 or rel.parts[0] != name):
            raise SystemExit(f"Lean source outside checked library: {rel}")
print("Lean source layout verified.")
