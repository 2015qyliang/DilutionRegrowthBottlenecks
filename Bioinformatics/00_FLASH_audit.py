"""Audit an external pre-standardization paired read set against the revision files.

Inputs must already be demultiplexed. Provide the original FLASH options and
sampling seed explicitly. No historic options are inferred from the final table.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import random
import shlex
import subprocess
import sys
import tempfile

DATA = Path(__file__).resolve().parent / "Data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--paired", type=Path, required=True, help="directory with SAMPLE_R1.fastq and SAMPLE_R2.fastq")
parser.add_argument("--out", type=Path, default=Path("results/Bioinformatics/FLASH"))
parser.add_argument("--flash", default="flash")
parser.add_argument("--options", required=True, help="quoted FLASH options, e.g. --options='...'")
parser.add_argument("--seed", required=True, type=int, help="seed for a reconstruction only")
a = parser.parse_args()
options = shlex.split(a.options)
if any(k.split("=", 1)[0] in {"--output-prefix", "--output-directory", "--compress", "--stdout",
                                 "--compress-prog", "--compress-prog-args", "--interleaved-input",
                                 "--interleaved-output", "--interleaved"}
       or k.startswith(("-o", "-d", "-z", "-c", "-I", "-O")) for k in options):
    parser.error("Output and compression options are controlled by this script.")
if a.out.resolve() == a.paired.resolve() or DATA in [a.out.resolve(), *a.out.resolve().parents]:
    parser.error("Use a separate output directory.")
a.out.mkdir(parents=True, exist_ok=True)
rng = random.Random(a.seed)
def records(src):
    with src.open("rb") as stream:
        while True:
            header = stream.readline()
            if not header:
                return
            seq, plus, qual = [stream.readline() for _ in range(3)]
            if not header.startswith(b"@") or not plus.startswith(b"+") or len(seq.rstrip()) != len(qual.rstrip()):
                raise ValueError(f"Malformed FASTQ: {src}")
            yield header + seq + plus + qual
with (DATA / "merged_inputs.tsv").open(encoding="utf-8-sig") as src:
    expected = list(csv.DictReader(src, delimiter="\t"))
totals = []
with (a.out / "merge_audit.tsv").open("w", newline="") as log:
    wr = csv.writer(log, delimiter="\t")
    wr.writerow(["sample","merged","retained","sha256","same_bytes_as_revision"])
    for row in expected:
        sid = row["sample"]
        pairs = [a.paired/(sid+"_R"+str(i)+".fastq") for i in [1,2]]
        with tempfile.TemporaryDirectory(dir=a.out.resolve()) as work:
            subprocess.run([a.flash,*options,"-d",work,"-o",sid,*map(str,pairs)],check=True)
            reads = list(records(Path(work)/(sid+".extendedFrags.fastq")))
        n = len(reads)
        keep = int(row["input_reads"])
        if n < keep:
            sys.exit("Insufficient merged reads for " + sid)
        order = sorted(rng.sample(range(n),keep)) if n > keep else range(n)
        dest = a.out / (sid+".fastq")
        with dest.open("wb") as target:
            for index in order:
                target.write(reads[index])
        sha = hashlib.sha256(dest.read_bytes()).hexdigest()
        totals.append((n,sha == row["sha256"]))
        wr.writerow([sid,n,keep,sha,totals[-1][1]])
print("Total merged:",sum(x[0] for x in totals),"of 7429952 reported")
if sum(x[0] for x in totals) != 7429952 or not all(x[1] for x in totals):
    sys.exit("Reconstruction does not verify the historical processed files. Inspect merge_audit.tsv.")
