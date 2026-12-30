"""e430: homology and template exposure of the full e422 census (batches 1-12).

See docs/e430_registration.md. Query and class rules are imported unchanged from
the paper's V2 and V5 scripts. Only accession, entry and chain are read from the
ledger rows.

Usage: python experiments/e430_census_exposure.py <repo_root>
"""
import collections
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
VER = ROOT / "paper/arxiv/verification"
sys.path.insert(0, str(VER))
import v2_prior_exposure as v2  # noqa: E402
import v5_templates as v5  # noqa: E402

BATCHES = range(1, 13)
CLOSE = ("SAME_ACCESSION", "SEQ95")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def block(b):
    return "1-4" if b <= 4 else "5-8" if b <= 8 else "9-12"


def read_ledger():
    first, cifs, inputs, flow = {}, collections.defaultdict(set), {}, collections.Counter()
    absent, codes = set(), collections.Counter()
    entries, pairs = set(), set()
    for b in BATCHES:
        p = ROOT / f"results/e427/batches/e422_batch{b:02d}_checkpoint.json"
        inputs[str(p.relative_to(ROOT))] = sha(p)
        d = json.loads(p.read_text())
        keys = {(r["accession"], r["entry"], r["chain"]) for r in d["rows"]}
        for acc in sorted({k[0] for k in keys}):
            first.setdefault(acc, b)
        entries |= {k[1] for k in keys}
        pairs |= {k[:2] for k in keys}
        flow["census_entries"] += d["census_entries"]
        flow["entries_with_mapping"] += d["entries_with_mappings"]
        flow["chain_segments"] += len(keys)
        for kind, lst in d["exclusions"].items():
            for x in lst:
                codes[f"{kind}:{x['code']}"] += 1
                if kind == "triple_failures" and x["code"] == "E422_ABSENT_FROM_SNAPSHOT":
                    absent.add(x["accession"])
        for r in d["receipts"]:
            m = v5.AFDB_RE.match(r["url"])
            if m:
                cifs[m.group(1)].add((r["raw_name"], r["sha256"]))
    flow |= {"scored_entries": len(entries), "accession_entry_pairs": len(pairs), "proteins": len(first)}
    return first, cifs, sorted(absent - set(first)), inputs, dict(flow), dict(codes)


def homology(f, accs, label):
    def one(acc):
        seq = v2.uniprot_seq(f, acc)
        return acc, {"seq_len": len(seq) if seq else None, **v2.exposure(f, acc, seq, v2.TRAIN_CUTOFF)}

    out = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        for i, (acc, rec) in enumerate(ex.map(one, accs)):
            out[acc] = rec
            if i % 50 == 0 or i + 1 == len(accs):
                print(label, i + 1, len(accs), flush=True)
    return out


def templates(f, first, cifs):
    per = {}
    for acc in first:
        names = sorted(cifs[acc])
        rec = {"n_model_files": len(names)}
        per[acc] = rec
        if len(names) != 1:
            rec["error"] = "expected exactly one model file"
            continue
        p = ROOT / "results/e422/raw" / names[0][0]
        if not p.exists() or sha(p) != names[0][1]:
            rec["error"] = "model file missing or SHA-256 mismatch"
            continue
        cif = v5.parse_cif(p.read_text())
        rec["raw_name"] = names[0][0]
        rec["target"] = (cif.get("_ma_target_ref_db_details") or [{}])[0].get("db_accession")
        rec["model_group"] = [m.get("model_group_name") for m in cif.get("_ma_model_list", [])]
        det = {t.get("template_id"): t for t in cif.get("_ma_template_details", [])}
        rec["templates"] = [{"pdb_id": t["db_accession_code"].upper(),
                             "chain": det.get(t.get("template_id"), {}).get("template_auth_asym_id")}
                            for t in cif.get("_ma_template_ref_db_details", []) if t.get("db_name") == "PDB"]
    pids = sorted({t["pdb_id"] for r in per.values() for t in r.get("templates", [])})
    with ThreadPoolExecutor(max_workers=3) as ex:
        look = dict(zip(pids, ex.map(lambda p: {"sifts": v5.sifts(f, p), "rcsb": v5.rcsb(f, p)}, pids)))
    print("template entries", len(pids), flush=True)
    for acc, r in per.items():
        if "error" in r:
            r["class"] = r["class_chain"] = "UNRESOLVED"
            continue
        hit = hit_chain = failed = False
        for t in r["templates"]:
            s = look[t["pdb_id"]]["sifts"]
            t["release"] = look[t["pdb_id"]]["rcsb"].get("initial_release_date")
            if not s["ok"]:
                failed = True
                continue
            keys = [k for k in s["uniprot"] if v5.same(acc, k)]
            hit |= bool(keys)
            hit_chain |= t["chain"] in {c for k in keys for c in s["chains"].get(k, [])}

        def cls(h):
            return "NONE" if not r["templates"] else "SAME_ACC" if h else "UNRESOLVED" if failed else "OTHER"
        r["class"], r["class_chain"] = cls(hit), cls(hit_chain)
    return per, look


def main():
    first, cifs, absent, inputs, flow, codes = read_ledger()
    assert len(first) == 400, len(first)
    fh, ft = v2.Fetcher(ROOT / "data/e430/homology"), v2.Fetcher(ROOT / "data/e430/templates")
    with ThreadPoolExecutor(max_workers=2) as ex:  # two different services: RCSB search and PDBe/RCSB data
        jh, jt = ex.submit(homology, fh, sorted(first), "roster"), ex.submit(templates, ft, first, cifs)
        hom, (tem, look) = jh.result(), jt.result()
    hx = homology(fh, absent, "excluded")

    def counts(table, accs, key="class"):
        return dict(collections.Counter(table[a][key] for a in accs))

    accs = sorted(first)
    old = json.loads((VER / "out/v2_prior_exposure.json").read_text())["accessions"]
    ext = json.loads((VER / "out/v2c_extension.json").read_text())["results"]["a_e427_e422_ledger_new"]["accessions"]
    ref = {a: r["training"]["class"] for a, r in (old | ext).items() if a in first and first[a] <= 4}
    t5 = json.loads((VER / "out/v5_templates.json").read_text())["results"]["per_accession"]
    blocks = {}
    for bl in ("1-4", "5-8", "9-12"):
        s = [a for a in accs if block(first[a]) == bl]
        blocks[bl] = {"n": len(s), "homology": counts(hom, s), "close": sum(hom[a]["class"] in CLOSE for a in s),
                      "template": counts(tem, s)}
    xt = collections.Counter(f"{hom[a]['class']}|{tem[a]['class']}" for a in accs)
    rel = [t["release"] for r in tem.values() for t in r.get("templates", []) if t.get("release")]
    stats = {
        "registration": "docs/e430_registration.md", "utc": datetime.now(timezone.utc).isoformat(),
        "n": len(accs), "homology": counts(hom, accs), "close": sum(hom[a]["class"] in CLOSE for a in accs),
        "template": counts(tem, accs), "template_chain_level": counts(tem, accs, "class_chain"),
        "blocks": blocks, "crosstab_homology_x_template": dict(sorted(xt.items())),
        "novel_with_same_protein_template": sorted(a for a in accs if hom[a]["class"] == "NOVEL"
                                                   and tem[a]["class"] == "SAME_ACC"),
        "no_same_accession_but_same_protein_template": sorted(
            a for a in accs if hom[a]["class"] != "SAME_ACCESSION" and tem[a]["class"] == "SAME_ACC"),
        "templates_per_model": dict(collections.Counter(len(r.get("templates", [])) for r in tem.values())),
        "template_release_range": [min(rel), max(rel)],
        "model_groups": dict(collections.Counter("; ".join(map(str, r.get("model_group", []))) for r in tem.values())),
        "target_mismatch": sorted(a for a, r in tem.items() if r.get("target") != a),
        "template_errors": {a: r["error"] for a, r in tem.items() if "error" in r},
        "agreement_v2": {"n": len(ref), "differ": {a: [ref[a], hom[a]["class"]] for a in ref
                                                     if ref[a] != hom[a]["class"]}},
        "agreement_v5": {"n": len(t5), "differ": {a: [r.get("template_class"), tem[a]["class"]] for a, r in t5.items()
                                                    if a in tem and r.get("template_class", "UNRESOLVED") != tem[a]["class"]},
                         "not_in_roster": sorted(set(t5) - set(tem))},
        "excluded": {"n": len(absent), "homology": counts(hx, absent),
                     "close": sum(hx[a]["class"] in CLOSE for a in absent)},
        "flow": flow, "exclusion_codes": codes,
    }
    out = ROOT / "results/e430"
    receipts = {"code_sha256": {n: sha(p) for n, p in (("e430", Path(__file__)), ("v2", VER / "v2_prior_exposure.py"),
                                                       ("v5", VER / "v5_templates.py"))},
                "inputs_sha256": inputs, "homology": fh.receipts, "templates": ft.receipts}
    for name, obj in (("proteins", {a: {"first_batch": first[a], "homology": hom[a], "template": tem[a]} for a in accs}),
                      ("excluded", hx), ("template_lookups", look), ("receipts", receipts), ("stats", stats)):
        (out / f"{name}.json").write_text(json.dumps(obj, indent=1, sort_keys=True))
    print(json.dumps(stats, indent=1))


if __name__ == "__main__":
    main()
