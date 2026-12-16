"""Demultiplexed archived R1/R2: verify mates, detect both primers, orient and trim.

Primer search is substitution only on the full IUPAC motif, with <=1 mismatch
and at most 20 preceding bases. The forward orientation is tested first, followed by the swapped orientation if needed.
Both mates use the oriented forward record's header. Each sequence retains its trimmed qualities.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from pathlib import Path
import re
import statistics
import sys

import os
ROOT = Path(os.environ.get("DADA_WORK", "results/Bioinformatics/DADA2")).resolve()
RAW = Path(os.environ.get("DADA_PAIRS", "inputs/paired")).resolve()
FWD = "ACTCCTACGGGAGGCAGCAG"
REV = "GGACTACHVGGGTWTCTAAT"
IUPAC = {"A":"A","C":"C","G":"G","T":"T","H":"ACT","V":"ACG","W":"AT","D":"AGT","B":"CGT"}

def compile_primer(seq, errors):
    bases = [c if len(IUPAC[c]) == 1 else "[" + IUPAC[c] + "]" for c in seq]
    patterns = ["".join(bases)]
    if errors:
        patterns += ["".join(bases[:k] + ["[ACGTN]"] + bases[k+1:]) for k in range(len(bases))]
    return re.compile(("(?:" + "|".join(patterns) + ")").encode())

def rc(primer):
    return primer.translate(str.maketrans("ACGTWHVDB", "TGCAWDBHV"))[::-1]

FR, RR = compile_primer(FWD,0), compile_primer(REV,0)
F1, R1 = compile_primer(FWD,1), compile_primer(REV,1)
# The opposite end of a short amplicon can occur in either read.
RB, FB = compile_primer(rc(REV),0), compile_primer(rc(FWD),0)

def locate(seq, exact, loose):
    hit = exact.search(seq,0,40)
    if hit: return (hit.end(),0)
    hit = loose.search(seq,0,40)
    return (hit.end(),1) if hit else (0,None)

def load_record(handle):
    h=handle.readline()
    if not h: return None
    s,plus,q = handle.readline().rstrip(b"\r\n"),handle.readline(),handle.readline().rstrip(b"\r\n")
    if not (h.startswith(b"@") and plus.startswith(b"+") and len(s)==len(q) and q):
        raise ValueError("Incomplete or malformed FASTQ record")
    return (h.rstrip(b"\r\n"),s,q)

def normalized_name(h):
    return re.sub(br"/[12]$",b"",h.split(None,1)[0])

def prepared(a,b):
    # Fast path for the documented orientation, evaluate the other direction when needed.
    af=locate(a[1],FR,F1)
    br=locate(b[1],RR,R1)
    if af[0] and br[0]:
        x,y,first,last,orientation=a,b,af,br,"forward"
    else:
        ar=locate(a[1],RR,R1)
        bf=locate(b[1],FR,F1)
        if not ar[0] or not bf[0]: return None
        x,y,first,last,orientation=b,a,bf,ar,"swapped"
    s,t=x[1][first[0]:],y[1][last[0]:]
    # Require full exact opposite primer and a plausible minimum insert.
    ex,ey=RB.search(s,100),FB.search(t,100)
    return (x[0],s[:ex.start() if ex else None],x[2][first[0]:first[0]+ex.start() if ex else None],
            t[:ey.start() if ey else None],y[2][last[0]:last[0]+ey.start() if ey else None],
            orientation,first,last,bool(ex),bool(ey))

def trim_one(path,maxf,maxr):
    sample=path.name.split("_")[0]
    target=ROOT/"pipeline"/"trimmed";target.mkdir(parents=True,exist_ok=True)
    cnt=Counter();offs=[Counter(),Counter()]
    # Files use LF only. Keep records uncompressed for fast downstream DADA2 filtering.
    filef=target/(sample+"_F.fastq");filer=target/(sample+"_R.fastq")
    with path.open("rb") as f, (RAW/(sample+"_R2.fastq")).open("rb") as r, filef.open("wb") as of, filer.open("wb") as orv:
        while True:
            a,b=load_record(f),load_record(r)
            if a is None or b is None:
                if a is not None or b is not None: raise ValueError("Unequal records "+sample)
                break
            if normalized_name(a[0])!=normalized_name(b[0]): raise ValueError("Mismatched mate "+sample)
            cnt["input"]+=1
            p=prepared(a,b)
            if p is None:
                cnt["primer_rejected"]+=1;continue
            cnt[p[5]]+=1;cnt["primer_retained"]+=1
            cnt["with_primer_mismatch"]+=int(p[6][1] or p[7][1])
            cnt["F_readthrough"]+=int(p[8]);cnt["R_readthrough"]+=int(p[9])
            for i in (0,1): offs[i][p[6+i][0]-20]+=1
            head=p[0]+b"\n"
            of.write(head+p[1][:maxf]+b"\n+\n"+p[2][:maxf]+b"\n")
            orv.write(head+p[3][:maxr]+b"\n+\n"+p[4][:maxr]+b"\n")
    fields=["input","primer_retained","primer_rejected","forward","swapped","with_primer_mismatch","F_readthrough","R_readthrough"]
    return [sample]+[cnt[k] for k in fields]+[",".join(f"{k}:{v}" for k,v in sorted(c.items())) for c in offs]


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    from itertools import repeat
    import argparse
    parser = argparse.ArgumentParser(description="Prepare the archived paired inputs for DADA2.")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    with (Path(__file__).parent / "Data/paired_inputs.tsv").open(encoding="utf-8-sig") as src:
        manifest = list(csv.DictReader(src, delimiter="\t"))
    paths = []
    for row in manifest:
        f = RAW / row["file"]
        if hashlib.sha256(f.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError("Archived FASTQ checksum mismatch for " + f.name)
        if row["end"] == "R1":
            paths.append(f)
    if len(paths) != 148 or len(manifest) != 296:
        raise ValueError("Expected 148 pairs of samples")
    (ROOT/"outputs").mkdir(parents=True, exist_ok=True)
    with (ROOT/"outputs/primer_tracking.tsv").open("w", newline="") as out, ProcessPoolExecutor(max_workers=args.workers) as pool:
        wr = csv.writer(out, delimiter="\t")
        wr.writerow(["sample","input","primer_retained","primer_rejected","forward","swapped",
                     "with_primer_mismatch","F_readthrough","R_readthrough","offsets_F","offsets_R"])
        for vals in pool.map(trim_one, sorted(paths), repeat(260), repeat(230)):
            wr.writerow(vals)
            print("Prepared", *vals[:3], flush=True)
    with (ROOT/"outputs/primer_tracking.tsv").open() as got, (Path(__file__).parent / "Data/dada2_pseudo/primer_tracking.tsv").open(encoding="utf-8-sig") as ref:
        if got.read().splitlines() != ref.read().splitlines():
            sys.exit("Trimming summary differs from the analysis checkpoint. Inspect primer_tracking.tsv.")
    print("MATCH primer tracking for all 148 samples")
