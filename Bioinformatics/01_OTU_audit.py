"""Documented OTU route for an input audit, distinct from the archived OTU checkpoint.

Use on the 148 standardized, demultiplexed merged FASTQs with the matching
reference resource. The original controller and reference checksums were not
recovered. A matching feature count alone does not establish a reproduction.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "Data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--merged", required=True, type=Path, help="directory with SAMPLE.fastq")
parser.add_argument("--gold", required=True, type=Path, help="RDP Gold reference FASTA")
parser.add_argument("--silva", type=Path, help="optional SILVA 138 NR99 reference FASTA with taxonomy in labels")
parser.add_argument("--vsearch", default="vsearch")
parser.add_argument("--threads", type=int, default=4)
parser.add_argument("--out", type=Path, default=HERE.parent / "results/Bioinformatics/OTU_audit")
args = parser.parse_args()
out = args.out.resolve()
if out == DATA or DATA in out.parents or args.merged.resolve() == out:
    sys.exit("Provide a separate output directory.")
out.mkdir(exist_ok=True, parents=True)
def run(*opts):
    cmd = [args.vsearch, *map(str, opts)]
    with (out / "commands.txt").open("a", encoding="utf-8") as log:
        log.write(subprocess.list2cmdline(cmd)+"\n")
    subprocess.run(cmd + ["--quiet"], check=True)

def fasta(path):
    name = None
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].strip().split(";")[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)

def table_by_sequence(tab, reps):
    seq = dict(fasta(reps))
    result = {}
    with tab.open(encoding="utf-8-sig") as src:
        reader = csv.reader(src, delimiter="\t")
        samples = next(reader)[1:]
        order = sorted(range(len(samples)), key=lambda i: samples[i])
        for row in reader:
            s = seq[row[0].split(";")[0]]
            if s in result:
                raise ValueError("Nonunique representative")
            result[s] = tuple(int(row[i+1]) for i in order)
    return sorted(samples), result

for ref in [args.gold, args.silva]:
    if ref and not ref.is_file():
        parser.error("Reference not found: " + str(ref))
with (DATA / "merged_inputs.tsv").open(encoding="utf-8-sig") as src:
    inputs = list(csv.DictReader(src, delimiter="\t"))
if len(inputs) != 148:
    sys.exit("Expected 148 samples")
pool = out / "filtered.fa"
with pool.open("w", encoding="ascii", newline="\n") as dest:
    for row in inputs:
        sid = row["sample"]
        f = args.merged / (sid + ".fastq")
        if hashlib.sha256(f.read_bytes()).hexdigest() != row["sha256"]:
            sys.exit("FASTQ differs from archived revision input: "+f.name)
        tmp = out / "sample.fa"
        run("--fastq_filter", f, "--fastq_ascii", 33, "--fastq_minlen", 200,
            "--fastq_maxlen", 550, "--fastq_maxee_rate", 0.01,
            "--fastaout", tmp, "--fasta_width", 0)
        for i, (_, s) in enumerate(fasta(tmp), 1):
            dest.write(f">{sid}.{i};sample={sid};\n{s}\n")
nonch = out / "nonchimeric.fa"
uniq, centroids, counts = out / "unique.fa", out / "OTU.fa", out / "counts.tsv"
run("--uchime_ref", pool, "--db", args.gold, "--nonchimeras", nonch,
    "--threads", args.threads, "--fasta_width", 0)
run("--derep_fulllength", nonch, "--minuniquesize", 2, "--sizeout", "--output", uniq)
run("--cluster_fast", uniq, "--id", 0.97, "--sizein", "--sizeout", "--threads", args.threads,
    "--centroids", centroids, "--relabel", "OTU_", "--fasta_width", 0)
run("--usearch_global", nonch, "--db", centroids, "--id", 0.8, "--threads", args.threads,
    "--otutabout", counts)
if args.silva:
    run("--usearch_global", centroids, "--db", args.silva, "--id", 0.8,
        "--maxaccepts", 1, "--threads", args.threads, "--blast6out", out / "silva_hits.tsv")
sm, archived = table_by_sequence(DATA/"OTUtable.txt", DATA/"archived_3483_otu_representatives.fasta")
sn, rerun = table_by_sequence(counts, centroids)
common = archived.keys() & rerun.keys()
matched = sum(archived[s] == rerun[s] for s in common)
report = (f"Archived features: {len(archived)}\nRebuilt features: {len(rerun)}\n"
          f"Common sequences: {len(common)}\nIdentical abundance profiles: {matched}\n")
(out / "comparison.txt").write_text(report, encoding="utf-8")
print(report)
if sm != sn or archived != rerun:
    sys.exit("MISMATCH. The archived table was left unchanged.")
