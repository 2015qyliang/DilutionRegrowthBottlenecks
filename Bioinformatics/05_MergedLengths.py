"""Verify the mean merged-read length reported in Supplementary Methods S2.

The 38,260 reads per sample are the standardized merged inputs, before filtering.
Their lengths cannot establish the total number of reads before standardization.
"""
import argparse
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "Data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--merged", type=Path, help="directory with SAMPLE.fastq for all 148 samples")
parser.add_argument("--out", type=Path, default=HERE.parent / "results/Bioinformatics")
a = parser.parse_args()
out = a.out.resolve()
if DATA in [out, *out.parents] or (a.merged and out == a.merged.resolve()):
    parser.error("Use a separate output directory.")

def read_tsv(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))

def summarize(path, expected):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("Archived FASTQ checksum mismatch for " + path.name)
    lines = raw.splitlines()
    if len(lines) % 4:
        raise ValueError("Incomplete FASTQ record in " + path.name)
    lengths = []
    for i in range(0, len(lines), 4):
        header, seq, plus, quality = lines[i:i+4]
        if not (header.startswith(b"@") and plus.startswith(b"+") and len(seq) == len(quality) > 0):
            raise ValueError("Invalid FASTQ record in " + path.name)
        lengths.append(len(seq))
    return len(lengths), sum(lengths)

manifest = read_tsv("merged_inputs.tsv")
groups = read_tsv("samplesGroup.txt")
labels = {r["SampleID"]: r["Group"] for r in groups}
if len(manifest) != 148 or len(groups) != 148 or len(labels) != 148 or set(labels) != {r["sample"] for r in manifest}:
    raise ValueError("Expected the same 148 samples in both input tables.")
name = "merged_lengths.tsv"
reference = read_tsv(name) if (DATA / name).exists() else []
if len(reference) != 148 and (not a.merged or reference):
    raise ValueError("Expected 148 archived length summaries.")
rows = []
total_reads = total_bases = 0
for i, m in enumerate(manifest):
    sample = m["sample"]
    if m["treatment"] != labels[sample] or int(m["input_reads"]) != 38260:
        raise ValueError("Unexpected treatment or input depth for " + sample)
    if a.merged:
        reads, bases = summarize(a.merged / (sample + ".fastq"), m["sha256"])
    else:
        reads, bases = int(reference[i]["reads"]), int(reference[i]["bases"])
    if reads != 38260 or bases <= 0:
        raise ValueError("Unexpected sequence totals for " + sample)
    row = dict(sample=sample, treatment=labels[sample], reads=str(reads), bases=str(bases),
               mean_length_bp=f"{bases / reads:.8f}")
    if reference and reference[i] != row:
        raise ValueError("Length summary mismatch for " + sample)
    rows.append(row)
    total_reads += reads
    total_bases += bases

mean = total_bases / total_reads
if total_reads != 5662480 or total_bases != 2364370819 or round(mean, 2) != 417.55:
    raise ValueError("Unexpected pooled length or depth.")
out.mkdir(parents=True, exist_ok=True)
with (out / name).open("w", encoding="utf-8", newline="") as dest:
    writer = csv.DictWriter(dest, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
if a.merged:
    print("PASS 148 merged FASTQ files, including SHA-256, sequence lengths and record counts.")
else:
    print("PASS 148 archived per-sample length summaries. FASTQs were not read.")
print(f"{total_reads:,} reads, {total_bases:,} bases, pooled mean {mean:.10f} bp ({mean:.2f} bp).")
