"""Verify the contents of the release, without writing into the repository."""
import hashlib
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
errors, files = [], set()
with (root/"SHA256SUMS").open(encoding="utf-8") as manifest:
    for row in manifest:
        digest, rel = row.rstrip("\r\n").split("  ", 1)
        p = (root/rel).resolve()
        if root not in p.parents or rel in files:
            sys.exit("Invalid manifest entry: " + rel)
        files.add(rel)
        if not p.is_file():
            errors.append("Missing: " + rel)
            continue
        sha = hashlib.sha256()
        with p.open("rb") as src:
            for chunk in iter(lambda: src.read(1048576), b""):
                sha.update(chunk)
        if sha.hexdigest() != digest:
            errors.append("Changed: " + rel)
if errors or not files:
    sys.exit("\n".join(errors) or "Empty manifest")
print(f"PASS SHA-256 for all {len(files)} listed files.")
