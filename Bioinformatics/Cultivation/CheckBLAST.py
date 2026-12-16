"""Repeat the isolate search and report the effect of the reference set (Table S17)."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "Bioinformatics/Cultivation/Data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--database-fasta", type=Path, help="override the isolate set in Table S17, sheet 1")
parser.add_argument("--out", type=Path, default=ROOT / "results/_work/Cultivation/BLAST")
a = parser.parse_args()
out = a.out.resolve()
out.mkdir(parents=True, exist_ok=True)
nodes = ROOT / "results/_work/Cultivation/Similarity_rule_audit.tsv"
if not nodes.exists():
    parser.error("First run Rscript --vanilla Bioinformatics/Cultivation/pipeline.R from the repository root.")
if not a.database_fasta:
    from openpyxl import load_workbook
    book = load_workbook(ROOT / "Table_S17/Table_S17.xlsx", read_only=True, data_only=True)
    records = book.worksheets[0].iter_rows(min_row=2, values_only=True)
    isolates = {r[1]: r[8].strip().upper() for r in records}
    book.close()
    if len(isolates) != 3112:
        raise ValueError("Check the isolate IDs on the first sheet.")
    db = out / "S17.fasta"
    db.write_text("".join(f">{name}\n{seq}\n" for name, seq in isolates.items()), encoding="ascii")
else:
    db = a.database_fasta.resolve()
if not db.is_file():
    parser.error("Cannot find the reference FASTA.")
with tempfile.TemporaryDirectory() as work:
    subprocess.run(["makeblastdb", "-in", str(db), "-out", "cultured",
                    "-dbtype", "nucl", "-parse_seqids"], cwd=work, check=True)
    subprocess.run(["blastn", "-query", str(DATA/"03-subAllOtus.fasta"), "-db", "cultured",
                    "-evalue", "1e-5", "-max_target_seqs", "1", "-outfmt", "6",
                    "-out", str(out/"hits.tsv")], cwd=work, check=True)

def read_hits(path):
    hits = {}
    with path.open(encoding="utf-8-sig") as src:
        for row in csv.reader(src, delimiter="\t"):
            if row:
                if row[0] in hits:
                    raise ValueError("Multiple alignments for " + row[0] + ". Review before aggregation.")
                hits[row[0]] = (row[1], float(row[2]))
    return hits

hits = read_hits(out/"hits.tsv")
old = read_hits(DATA/"Blast2Cultured.txt")
kept, high, same = [], [], 0
with nodes.open(encoding="utf-8-sig") as src, (out/"compare.tsv").open("w", newline="", encoding="utf-8") as dest:
    wr = csv.writer(dest, delimiter="\t")
    wr.writerow(["S17_row","Group","OTU","HistoricalMatch","OriginalBest","OriginalIdentity",
                 "RerunBest","RerunIdentity","RerunAt85","RerunAt97"])
    for j, r in enumerate(csv.DictReader(src, delimiter="\t"), 2):
        otu = r["OTU"]
        tag, pct = hits.get(otu, ("", None))
        at85, at97 = (pct or 0) >= 85, (pct or 0) >= 97
        if at85:
            kept.append(otu)
        if at97:
            high.append(otu)
        same += r["HistoricalMatch"] == "TRUE" and old.get(otu) == hits.get(otu)
        wr.writerow([j, r["Group"], otu, r["HistoricalMatch"], r["Best"], r["PercentIdentity"],
                     tag, pct, at85, at97])
print("Query hits:", len(hits), "same ID and identity as archive:", sum(hits.get(k)==v for k,v in old.items()))
print("Historical matched records with the same ID and identity:", same, "/ 96")
print(">=85%:", len(kept), "node records,", len(set(kept)), "distinct OTUs")
print(">=97%:", len(high), "node records")
