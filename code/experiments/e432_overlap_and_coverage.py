"""e432: overlap of close relatives with scored residues, and protein-level uncertainty of coverage.

See docs/e432_registration.md. Usage: python -I experiments/e432_overlap_and_coverage.py <repo_root> [overlap|coverage]
"""
import collections
import csv
import gzip
import hashlib
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

R = Path(sys.argv[1]).resolve()
OUT = R / "results/e432"
BULK = R / "results/e431/work/bulk"
CUTOFF = "2018-04-30"
UNRESOLVED = ("A6ZSR0", "Q4Q5L3")


def ledger(b):
    return json.loads((R / f"results/e427/batches/e422_batch{b:02d}_checkpoint.json").read_text())["rows"]


def group(x):
    return "most" if x >= 0.8 else "part" if x >= 0.1 else "little"


def overlap():
    pos, pair, first = collections.defaultdict(set), collections.defaultdict(set), {}
    for b in range(1, 13):
        for r in ledger(b):
            a, p = r["accession"], int(r["uniprot_pos"])
            pos[a].add(p)
            pair[a, r["entry"]].add(p)
            first.setdefault(a, b)
    release = json.loads((R / "results/e431/release_tables.json").read_text())
    for n, h in release["inputs_sha256"].items():
        assert hashlib.sha256((BULK / n).read_bytes()).hexdigest() == h, n
    old = {k for k, v in json.loads((BULK / "dates.json").read_text()).items() if v[0] <= CUTOFF}
    cover = collections.defaultdict(lambda: collections.defaultdict(set))  # accession -> chain -> positions
    with gzip.open(BULK / "pdb_chain_uniprot.tsv.gz", "rt") as f:
        next(f)
        for r in csv.DictReader(f, delimiter="\t"):
            if r["SP_PRIMARY"] in pos and r["PDB"].lower() in old:
                cover[r["SP_PRIMARY"]][r["PDB"].lower() + "_" + r["CHAIN"]] |= set(
                    range(int(r["SP_BEG"]), int(r["SP_END"]) + 1))
    with gzip.open(BULK / "train.tsv.gz", "rt") as f:
        for line in f:
            q, t, nid, alen, qs, _, _, _, _, _, _, qa, ta = line.rstrip("\n").split("\t")
            if q in pos and int(nid) / int(alen) >= 0.95:
                p, got = int(qs), set()
                for x, y in zip(qa, ta):
                    if x != "-":
                        if y != "-":
                            got.add(p)
                        p += 1
                cover[q][t] |= got

    def shares(a, want):
        best, name, union = 0.0, None, set()
        for c, s in cover[a].items():
            hit = s & want
            union |= hit
            if len(hit) / len(want) > best:
                best, name = len(hit) / len(want), c
        return best, name, len(union) / len(want)
    rows = {}
    for a in sorted(pos):
        best, name, union = shares(a, pos[a])
        rows[a] = {"first_batch": first[a], "scored_positions": len(pos[a]), "close_relative": bool(cover[a]),
                   "best_chain": name, "best_share": round(best, 6), "all_chains_share": round(union, 6)}
    pairs = {f"{a}|{e}": round(shares(a, want)[0], 6) for (a, e), want in sorted(pair.items())}
    ok = [a for a in rows if a not in UNRESOLVED]
    close = [a for a in ok if rows[a]["close_relative"]]
    blk = {n: [a for a in close if lo <= first[a] <= hi] for n, lo, hi in (("1-4", 1, 4), ("5-8", 5, 8), ("9-12", 9, 12))}
    cp = [k for k in pairs if k.split("|")[0] in set(close)]
    stats = {
        "n": len(rows), "close": len(close),
        "groups_best_chain": dict(collections.Counter(group(rows[a]["best_share"]) for a in close)),
        "groups_all_chains": dict(collections.Counter(group(rows[a]["all_chains_share"]) for a in close)),
        "at_least_50_best_chain": sum(rows[a]["best_share"] >= 0.5 for a in close),
        "at_least_50_all_chains": sum(rows[a]["all_chains_share"] >= 0.5 for a in close),
        "median_best_share": float(np.median([rows[a]["best_share"] for a in close])),
        "blocks": {n: {"n": sum(lo <= first[a] <= hi for a in rows),
                       **collections.Counter(group(rows[a]["best_share"]) for a in blk[n])}
                   for n, lo, hi in (("1-4", 1, 4), ("5-8", 5, 8), ("9-12", 9, 12))},
        "pairs": {"n": len(pairs), "close": len(cp), **collections.Counter(group(pairs[k]) for k in cp)},
        "unresolved_from_sifts": {a: rows[a]["best_share"] for a in UNRESOLVED}}
    save("overlap", {"stats": stats, "proteins": rows, "pairs": pairs})
    print(json.dumps(stats, indent=1))


def load_p5():
    fin = lambda v: isinstance(v, (int, float)) and math.isfinite(v)  # noqa: E731
    rows = [r for b in range(1, 5) for r in ledger(b)]
    rows = [r for r in rows if all(fin(r.get(k)) for k in ("lddt", "plddt", "d_kabsch", "b_factor_z"))
            and 0.0 <= r["plddt"] < 100.01]
    names = sorted({r["accession"] for r in rows})
    ix = {n: i for i, n in enumerate(names)}
    return names, np.array([ix[r["accession"]] for r in rows]), np.array([float(r["lddt"]) for r in rows])


def one(order, a, y, n):
    """Coverage at 0.90 and 0.95 for one ordering of the protein indices (registered 50/25/25 rule)."""
    m = len(order)
    t = m // 2
    c = (m - t) // 2
    role = np.full(n, 3, dtype=np.int8)
    role[order[:t]], role[order[t:t + c]], role[order[t + c:]] = 0, 1, 2
    g = role[a]
    mid = float(np.median(y[g == 0]))
    s = np.sort(np.abs(y[g == 1] - mid))
    e = y[g == 2]
    out = []
    for lv in (0.90, 0.95):
        q = s[math.ceil((s.size + 1) * (1.0 - (1.0 - lv))) - 1]
        out.append(float(((mid - q <= e) & (e <= mid + q)).mean()))
    return out


def seeds(rng):
    names, a, y = load_p5()
    return [one(np.random.default_rng(s).permutation(len(names)), a, y, len(names)) for s in rng]


def leave_out(ks):
    names, a, y = load_p5()
    n = len(names)
    keys = [np.random.default_rng(10000 + s).random(n) for s in range(400)]
    return [(k, np.mean([one(np.array([i for i in np.argsort(w) if i != k]), a, y, n) for w in keys], axis=0).tolist())
            for k in ks]


def coverage():
    names, a, _ = load_p5()
    n = len(names)
    with ProcessPoolExecutor(3) as ex:
        cov = np.array([x for part in ex.map(seeds, [range(i, i + 100) for i in range(0, 2200, 100)]) for x in part])
        loo = dict(x for part in ex.map(leave_out, [[-1]] + [list(range(i, min(i + 5, n))) for i in range(0, n, 5)])
                   for x in part)
    full = np.array(loo.pop(-1))
    v = np.array([loo[k] for k in range(n)])
    se = np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))
    est = cov.mean(0)
    st = {"n_proteins": n, "n_residues": int(a.size), "target": [0.90, 0.95], "estimate_2200_splits": est.tolist(),
          "jackknife_se": se.tolist(), "interval_95": [[e - 1.96 * s, e + 1.96 * s] for e, s in zip(est, se)],
          "single_split_p5_p95": np.percentile(cov, [5, 95], axis=0).T.tolist(), "full_sample_400_orderings": full.tolist(),
          "rule": {str(k): {"mean": cov[:k].mean(0).tolist(),
                            "threshold": [t - 3 * s / math.sqrt(k) for t, s in zip((0.90, 0.95), cov[:k].std(0, ddof=1))]}
                   for k in (200, 400, 600, 800, 1000, 2200)},
          "most_influential": [[names[k], (v[k] - full).round(5).tolist()] for k in np.argsort(-np.abs(v[:, 1] - full[1]))[:5]]}
    save("coverage", {"stats": st, "leave_one_out": {names[k]: loo[k] for k in range(n)}, "splits": cov.tolist()})
    print(json.dumps(st, indent=1))


def save(name, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    {"overlap": overlap, "coverage": coverage}[sys.argv[2]]()
