"""e432 amendment 1: jackknife variance of mean coverage with ordering noise removed. See docs/e432_amendment1.md.

Usage: python -I experiments/e432_jackknife_noise.py <repo_root>
"""
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np  # noqa: E402

R = Path(sys.argv[1]).resolve()
LEVELS = (0.90, 0.95)


def load():
    """Residue counts per protein and distinct lDDT value (all inputs are finite; checked)."""
    acc, y = [], []
    for b in range(1, 5):
        for r in json.loads((R / f"results/e427/batches/e422_batch{b:02d}_checkpoint.json").read_text())["rows"]:
            if all(isinstance(r.get(k), (int, float)) and math.isfinite(r[k])
                   for k in ("lddt", "plddt", "d_kabsch", "b_factor_z")) and 0.0 <= r["plddt"] < 100.01:
                acc.append(r["accession"])
                y.append(float(r["lddt"]))
    names, a = np.unique(acc, return_inverse=True)
    grid, g = np.unique(y, return_inverse=True)
    count = np.zeros((len(names), len(grid)), dtype=np.float32)
    np.add.at(count, (a, g), 1)
    return names, grid, count


def cover(orders, grid, count):
    """Coverage at both levels for each row of orders (protein indices, registered 50/25/25 rule)."""
    m = orders.shape[1]
    t = m // 2
    c = (m - t) // 2
    pick = [np.zeros((len(orders), len(count)), dtype=np.float32) for _ in range(3)]
    for w, part in zip(pick, (orders[:, :t], orders[:, t:t + c], orders[:, t + c:])):
        np.put_along_axis(w, part, 1, axis=1)
    fit, cal, test = (w @ count for w in pick)
    out = np.empty((len(orders), 2))
    for i in range(len(orders)):
        cs = np.cumsum(fit[i], dtype=np.float64)
        n = int(cs[-1])
        mid = (grid[np.searchsorted(cs, (n - 1) // 2 + 1)] + grid[np.searchsorted(cs, n // 2 + 1)]) / 2
        dev = np.abs(grid - mid)
        o = np.argsort(dev)
        cc = np.cumsum(cal[i][o], dtype=np.float64)
        for j, lv in enumerate(LEVELS):
            q = dev[o[np.searchsorted(cc, math.ceil((cc[-1] + 1) * (1.0 - (1.0 - lv))))]]
            out[i, j] = test[i][(mid - q <= grid) & (grid <= mid + q)].sum(dtype=np.float64) / test[i].sum(dtype=np.float64)
    return out


def block(job):
    first, size = job
    names, grid, count = load()
    n = len(names)
    keys = [np.random.default_rng(first + s).random(n) for s in range(size)]
    orders = np.array([np.argsort(w) for w in keys])
    return [cover(orders[orders != k].reshape(size, n - 1), grid, count).mean(0).tolist() for k in range(n)]


def variances(v):
    """v[set, protein, level] -> (noise-free variance, plain variance)."""
    n = v.shape[1]
    d = v - v.mean(1, keepdims=True)
    s = len(v)
    total = d.sum(0)
    cross = (total ** 2 - (d ** 2).sum(0)) / (s * (s - 1))
    return (n - 1) / n * cross.sum(0), (n - 1) / n * (d.mean(0) ** 2).sum(0)


def main():
    old = json.loads((R / "results/e432/coverage.json").read_text())
    names, grid, count = load()
    perm = np.array([np.random.default_rng(s).permutation(len(names)) for s in range(50)])
    assert np.abs(cover(perm, grid, count) - np.array(old["splits"][:50])).max() < 1e-12, "differs from registered code"
    with ProcessPoolExecutor(3) as ex:
        v = np.array(list(ex.map(block, [(20000 + 400 * b, 400) for b in range(20)])))
    est = np.array(old["stats"]["estimate_2200_splits"])
    mcse = np.array(old["splits"]).std(0, ddof=1) / math.sqrt(len(old["splits"]))
    res = {}
    for name, part in (("all", v), ("first_half", v[:10]), ("second_half", v[10:])):
        free, plain = variances(part)
        se = np.sqrt(np.maximum(free, 0) + mcse ** 2)
        res[name] = {"jackknife_se": np.sqrt(np.maximum(free, 0)).tolist(), "variance": free.tolist(),
                     "plain_jackknife_se": np.sqrt(plain).tolist(),
                     "total_se": se.tolist(), "interval_95": [[e - 1.96 * s, e + 1.96 * s] for e, s in zip(est, se)]}
    out = {"estimate": est.tolist(), "mcse_2200": mcse.tolist(), "results": res, "proteins": names.tolist(),
           "leave_one_out_by_set": v.round(9).tolist()}
    (R / "results/e432/jackknife_noise.json").write_text(json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n")
    print(json.dumps({k: out[k] for k in ("estimate", "mcse_2200", "results")}, indent=1))


if __name__ == "__main__":
    main()
