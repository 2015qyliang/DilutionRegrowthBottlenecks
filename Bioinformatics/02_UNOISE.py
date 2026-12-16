"""Rebuild the UNOISE sensitivity table from merged FASTQ or saved filtered uniques."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import shutil
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "Data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--vsearch", default="vsearch")
parser.add_argument("--merged", type=Path, help="directory with SAMPLE.fastq (Phred+33)")
parser.add_argument("--out", type=Path, default=HERE.parent / "results/Bioinformatics/UNOISE")
parser.add_argument("--check-filter", action="store_true", help="stop after the filtered-unique SHA-256 check")
parser.add_argument("--threads", type=int, default=4)
a = parser.parse_args()
out = a.out.resolve()
out.mkdir(parents=True, exist_ok=True)
if not shutil.which(a.vsearch):
    sys.exit("Install VSEARCH 2.32.0 or pass --vsearch <path>.")
if out == DATA or DATA in out.parents:
    sys.exit("Choose an output directory outside Data.")
def run(*opts):
    subprocess.run([a.vsearch, *map(str, opts), "--quiet"], check=True)
def read_tsv(name):
    with (DATA / name).open(encoding="utf-8-sig") as src:
        return list(csv.DictReader(src, delimiter="\t"))

samples = sorted(s["SampleID"] for s in read_tsv("samplesGroup.txt"))
if len(set(samples)) != 148:
    raise ValueError("Expected 148 samples")
all_reads = out / "all_uniques.fa"
if a.merged:
    manifest = {s["sample"]:s for s in read_tsv("merged_inputs.tsv")}
    with all_reads.open("wb") as target:
        for sample in samples:
            src = a.merged / (sample + ".fastq")
            if hashlib.sha256(src.read_bytes()).hexdigest() != manifest[sample]["sha256"]:
                raise ValueError("Archived FASTQ checksum mismatch for " + sample)
            fa, uniq = out/"filtered.fa", out/"unique.fa"
            run("--fastq_filter", src, "--fastq_ascii", 33, "--fastq_maxee", 2, "--fastq_maxns", 0,
                "--fastaout", fa, "--fasta_width", 0)
            run("--fastx_uniques", fa, "--strand", "plus", "--sizeout", "--fastaout", uniq,
                "--fasta_width", 0, "--relabel", "U")
            with uniq.open("rb") as stream:
                for line in stream:
                    if line.startswith(b">"):
                        lab, size = line[1:].strip().split(b";size=")
                        tag = sample.encode()
                        line = b">"+tag+b"."+lab+b";sample="+tag+b";size="+size+b"\n"
                    target.write(line.rstrip(b"\r\n")+b"\n")
else:
    # Filtered uniques are ordered by sample, with the original multiplicities retained.
    with all_reads.open("wb") as target:
        for group in sorted({s["Group"] for s in read_tsv("samplesGroup.txt")}):
            with gzip.open(DATA/"Filtered_uniques"/(group+".fa.gz"), "rb") as stream:
                shutil.copyfileobj(stream, target)
with all_reads.open("rb") as src:
    sha = hashlib.sha256()
    for block in iter(lambda: src.read(1048576), b""):
        sha.update(block)
if sha.hexdigest() != (DATA/"Filtered_uniques/combined.sha256").read_text().strip():
    raise ValueError("Filtered reads differ from the analysis checkpoint")
print("Checked filtered uniques for 148 samples.", flush=True)
if a.check_filter:
    sys.exit(0)
pooled, keep, raw = out/"pooled.fa", out/"pooled_ms2.fa", out/"unoise_raw.fa"
reps, counts = out/"centroids_UNOISE_ms2.fa", out/"table_UNOISE_ms2_map97.tsv"
run("--derep_fulllength", all_reads, "--sizein", "--sizeout", "--strand", "plus",
    "--output", pooled, "--fasta_width", 0)
run("--sortbysize", pooled, "--sizein", "--sizeout", "--minsize", 2, "--output", keep, "--fasta_width", 0)
run("--cluster_unoise", keep, "--minsize", 2, "--unoise_alpha", 2, "--sizein", "--sizeout",
    "--threads", a.threads, "--centroids", raw, "--fasta_width", 0)
run("--uchime3_denovo", raw, "--sizein", "--sizeout", "--abskew", 16,
    "--nonchimeras", reps, "--relabel", "ASV_", "--fasta_width", 0)
run("--usearch_global", all_reads, "--db", reps, "--id", 0.97, "--strand", "plus",
    "--sizein", "--threads", a.threads, "--otutabout", counts)
for f in [reps, counts]:
    if f.read_text().splitlines() != (DATA/f.name).read_text().splitlines():
        sys.exit("Rebuilt output differs from the archived result: "+f.name)
    print("MATCH", f.name)
