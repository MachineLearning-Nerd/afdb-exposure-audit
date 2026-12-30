"""Write results/e430/census_flow.json: who was scored or excluded in batches 1-12, without any score.

Post hoc helper for the public repository. From the corrected ledger it copies only entry, chain, accession
and exclusion code, so the per-residue lDDT and pLDDT values of batches 5-12 are not released. The second
part lists the AFDB model names and creation dates behind the isoform exclusions (stored AFDB responses).

Usage: python -I experiments/e430_release_flow.py <repo_root>
"""
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()


def main():
    batches, api, scored = {}, {}, set()
    for b in range(1, 13):
        p = ROOT / f"results/e427/batches/e422_batch{b:02d}_checkpoint.json"
        raw = p.read_bytes()
        d = json.loads(raw)
        keys = sorted({(r["entry"], r["chain"], r["accession"]) for r in d["rows"]})
        scored |= {k[2] for k in keys}
        batches[str(b)] = {
            "checkpoint_file_sha256": hashlib.sha256(raw).hexdigest(),
            "census_entries": d["census_entries"], "entries_with_mappings": d["entries_with_mappings"],
            "scored_chain_segments": keys,
            "mapping_failures": [[x["entry"], x["code"]] for x in d["exclusions"]["mapping_failures"]],
            "sifts_segment_failures": [[x["entry"], x["chain"], x["accession"], x["code"]]
                                       for x in d["exclusions"]["triple_failures"]]}
        for r in d["receipts"]:
            m = re.search(r"/api/prediction/([^/?]+)$", r["url"])
            if m and r["status"] == 200:
                api[m.group(1)] = (r["raw_name"], r["sha256"])
    listed = {}
    for acc, (name, sha) in sorted(api.items()):
        body = (ROOT / "results/e422/raw" / name).read_bytes()
        assert hashlib.sha256(body).hexdigest() == sha, acc
        listed[acc] = [[o["uniprotAccession"], o["modelEntityId"], o["modelCreatedDate"][:10]]
                       for o in json.loads(body)]
    admitted = {r["accession"].split("-")[0]: r["accession"]
                for r in json.loads((ROOT / "results/e422/manifest_checkpoint.json").read_text())["records"]}
    out = {"note": __doc__.split("\n\n")[1], "batches": batches,
           "afdb_models_listed": {a: v for a, v in listed.items() if a in admitted},
           "admitted_accession": {a: admitted[a] for a in listed if a in admitted}}
    dst = ROOT / "results/e430/census_flow.json"
    dst.write_text(json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n")
    iso = [a for a, v in out["admitted_accession"].items() if "-" in v]
    print(dst, dst.stat().st_size, "listed", len(listed), "admitted", len(out["admitted_accession"]), "isoform", len(iso))
    print("scored proteins with any isoform listed:", sum(len(listed[a]) > 1 for a in scored if a in listed),
          "scored without a stored response:", sum(a not in listed for a in scored))


main()
