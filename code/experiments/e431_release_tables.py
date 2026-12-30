"""Write results/e431/release_tables.json: compact inputs behind the e431 numbers quoted in the paper.

Second reading of the MMseqs2 output of e431 part C (the class rule is written here, not taken from the
verification agent's code), deposition and release dates of the AlphaFlow test chains, and the outcome of the
320-file download check. See docs/e431_registration.md and docs/e431_results.md.

Usage: python -I experiments/e431_release_tables.py <repo_root>
"""
import collections
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

R = Path(sys.argv[1]).resolve()
W = R / "results/e431/work"
CUTOFF = "2018-04-30"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    scored = json.loads((R / "results/e430/proteins.json").read_text())
    excluded = json.loads((R / "results/e430/excluded.json").read_text())
    want = set(scored) | set(excluded)
    dates = json.loads((W / "bulk/dates.json").read_text())
    old = {k for k, v in dates.items() if v[0] <= CUTOFF}
    same, span = collections.defaultdict(set), collections.defaultdict(int)
    with gzip.open(W / "bulk/pdb_chain_uniprot.tsv.gz", "rt") as f:
        next(f)
        for r in csv.DictReader(f, delimiter="\t"):
            a = r["SP_PRIMARY"]
            if a in want and r["PDB"].lower() in old:
                same[a].add(r["PDB"].lower())
                span[a] = max(span[a], int(r["SP_END"]) - int(r["SP_BEG"]) + 1)
    best, cov95, size = collections.defaultdict(float), collections.defaultdict(int), {}
    with gzip.open(W / "bulk/train.tsv.gz", "rt") as f:
        for line in f:
            q, t, nid, alen, qs, qe, ql = line.split("\t")[:7]
            if q in want:
                i = int(nid) / int(alen)
                size[q] = int(ql)
                best[q] = max(best[q], i)
                if i >= 0.95:
                    cov95[q] = max(cov95[q], int(qe) - int(qs) + 1)
    table = {a: {"group": "scored" if a in scored else "excluded", "sequence_length": size.get(a),
                 "same_accession_entries": len(same[a]), "longest_sifts_span": span[a],
                 "best_identity": round(best[a], 6), "longest_alignment_at_95": cov95[a]} for a in sorted(want)}
    chk = json.loads((W / "stage1/dateCheck.json").read_text())["test"]
    dl = json.loads((W / "stage1/Jdetails.json").read_text())
    out = {"cutoff": CUTOFF, "search": table,
           "alphaflow_test_dates": {k: {"release": v[0], "deposit": v[1]} for k, v in sorted(chk.items())},
           "download_check": [{"url": x["url"], "sha256_stored": x["hash"], "sha256_new": x["new_hash"],
                               "result": x["result"]} for x in dl],
           "inputs_sha256": {n: sha(W / "bulk" / n) for n in ("train.tsv.gz", "pdb_chain_uniprot.tsv.gz", "dates.json")}}
    p = R / "results/e431/release_tables.json"
    p.write_text(json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n")
    print(p, p.stat().st_size, collections.Counter(x["result"] for x in out["download_check"]))


main()
