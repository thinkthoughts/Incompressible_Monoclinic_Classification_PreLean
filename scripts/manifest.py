"""Verify every distributed file without writing to the checkout."""
import hashlib
from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]
seen = set()
failures = []
for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
    digest, name = line.split("  ", 1)
    path = root / name
    if (not re.fullmatch("[0-9a-f]{64}", digest) or name in seen or
            not path.resolve().is_relative_to(root) or path.is_symlink()):
        raise SystemExit(f"Invalid manifest entry for {name}")
    seen.add(name)
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        failures.append(name)
if not seen or failures:
    raise SystemExit("Empty manifest or missing or changed files\n" + "\n".join(failures))
print(f"SHA-256 verified for {len(seen)} distributed files.")
