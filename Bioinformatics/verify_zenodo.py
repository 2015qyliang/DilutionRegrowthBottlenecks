"""Check one or more local downloads against the published Zenodo checksums.

Run from the repository root with archive paths or one directory of downloads.
The optional pool check reads only the 2,400 group tables inside the original ZIP.
"""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def check_pool(path):
    ref = read_tsv(HERE / "Assembly/Data/runs_long.tsv")
    expected = {(r["task"], r["treatment"]): r for r in ref}
    tasks = {r["task"] for r in ref}
    if len(ref) != 14400 or len(expected) != 14400 or len(tasks) != 2400:
        raise ValueError("Unexpected pool table dimensions")
    groups = {"D0", "D1", "D3", "D5", "D6", "D7"}
    fields = ("HoS", "HeS", "DL", "HD", "DR")
    output = []
    with ZipFile(path) as archive:
        for task in sorted(tasks):
            name = f"R1M1_PoolSensitivityBasedAll/{task}/PD.ProcessImportance_EachGroup.csv"
            with archive.open(name) as part, io.TextIOWrapper(part, encoding="utf-8-sig", newline="") as stream:
                selected = [r for r in csv.DictReader(stream) if r["Group"] in groups]
            if len(selected) != 6 or {r["Group"] for r in selected} != groups:
                raise ValueError("Incomplete group rows in " + name)
            for row in selected:
                g = row["Group"]
                key = expected[task, g]
                method, size, _, seed = task.split("_")
                if method != key["method"] or size != key["pool_size"] or int(seed) != int(key["seed"]):
                    raise ValueError("Inconsistent task identifiers for " + task)
                values = {k: float(row[k]) for k in fields}
                values["deterministic"] = values["HoS"] + values["HeS"]
                if any(not math.isclose(x, float(key[k]), rel_tol=0, abs_tol=1e-12)
                       for k, x in values.items()):
                    raise ValueError(f"Unmatched process estimates for {task} {g}")
                output.append(dict(key, **values))
    target = HERE.parent / "results/_work/Assembly/Pool/runs_long.tsv"
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(ref[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    print("PASS 2,400 pool fits, 14,400 groups and 72,000 process estimates.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+", help="ZIP files or a directory with all six ZIPs")
    parser.add_argument("--pool", action="store_true", help="also check the individual pool exports")
    args = parser.parse_args()
    records = {r["Archive"]: r for r in read_tsv(HERE / "Data/Zenodo_files.tsv")}
    paths = args.paths
    if len(paths) == 1 and paths[0].is_dir():
        paths = [paths[0] / name for name in records]
    if args.pool and "PoolSensitivityBasedAll.zip" not in {p.name for p in paths}:
        parser.error("--pool requires PoolSensitivityBasedAll.zip")
    for path in paths:
        if path.name not in records:
            parser.error("Unknown download name: " + path.name)
        record = records[path.name]
        if path.stat().st_size != int(record["Bytes"]):
            raise ValueError("Unexpected file size for " + path.name)
        digest = hashlib.md5()  # Zenodo publishes MD5 for file integrity.
        with path.open("rb") as f:
            for part in iter(lambda: f.read(4 * 1024 * 1024), b""):
                digest.update(part)
        if digest.hexdigest() != record["MD5"]:
            raise ValueError("Checksum mismatch for " + path.name)
        print("PASS", path.name, flush=True)
        if args.pool and path.name == "PoolSensitivityBasedAll.zip":
            check_pool(path)


if __name__ == "__main__":
    main()
