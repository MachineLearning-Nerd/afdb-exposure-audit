"""Figure 2 of revision 11: homology exposure of the census proteins (Section 6.1).

Draws the stored e430 classes and calculates nothing new. Each bar is one group of
proteins, split by the strongest hit in the training-era PDB.

Usage: python -I make_figure_exposure_rev11.py <root> <out_dir>
Reads  <root>/results/e430/{proteins,excluded}.json
Writes <out_dir>/f3_exposure.{pdf,png} and <out_dir>/f3_exposure_numbers.json
"""
import json
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, INK2 = "#1a1a19", "#52514e"
# strongest hit first; three blues checked as an ordinal ramp, grey for no hit
CLASSES = [("SAME_ACCESSION", "same protein", "#0d366b", "#ffffff"),
           ("SEQ95", "≥95% identity", "#2a78d6", "#ffffff"),
           ("SEQ30", "≥30% and <95%", "#86b6ef", INK),
           ("NOVEL", "no hit at ≥30%", "#e4e3df", INK),
           ("QUERY_FAILED", "unresolved", "#ffffff", INK)]
CLOSE = ("SAME_ACCESSION", "SEQ95")

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
    "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "xtick.major.size": 2.5,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "hatch.linewidth": 0.5})


def groups(root):
    scored = json.loads((root / "results/e430/proteins.json").read_text())
    excluded = json.loads((root / "results/e430/excluded.json").read_text())

    def batches(lo, hi):
        return Counter(r["homology"]["class"] for r in scored.values() if lo <= r["first_batch"] <= hi)
    return [("All 12 batches", batches(1, 12)), ("Batches 1–4", batches(1, 4)), ("Batches 5–8", batches(5, 8)),
            ("Batches 9–12", batches(9, 12)), ("Excluded proteins", Counter(r["class"] for r in excluded.values()))]


def main(root, out):
    out.mkdir(parents=True, exist_ok=True)
    data = groups(root)
    known = {c for c, *_ in CLASSES}
    assert all(set(g) <= known for _, g in data)
    fig, ax = plt.subplots(figsize=(7.0, 2.25))
    y = [0, 1.45, 2.4, 3.35, 4.8]
    for pos, (_, g) in zip(y, data):
        n, left = sum(g.values()), 0.0
        for c, _, colour, ink in CLASSES:
            w = 100 * g[c] / n
            if not w:
                continue
            failed = c == "QUERY_FAILED"
            ax.barh(pos, w, left=left, height=0.72, color=colour, edgecolor=INK2 if failed else "#ffffff",
                    linewidth=0.4 if failed else 1.2, hatch="//////" if failed else None)
            if w >= 3:
                ax.text(left + w / 2, pos, str(g[c]), ha="center", va="center", fontsize=7.5, color=ink)
            left += w
        k = sum(g[c] for c in CLOSE)
        ax.text(102, pos, f"{100 * k / n:.0f}%", va="center", fontsize=8.5, fontweight="bold", color=INK)
        ax.text(109.5, pos, f"{k} of {n}", va="center", fontsize=7.5, color=INK2)
    ax.text(102, -0.95, "close relative", va="center", fontsize=8, color=INK)
    ax.set_yticks(y, [f"{name} (n = {sum(g.values())})" for name, g in data])
    ax.set_ylim(5.3, -0.5)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("share of proteins (%)")
    ax.tick_params(axis="y", length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    keys = [plt.Rectangle((0, 0), 1, 1, facecolor=colour, edgecolor=INK2 if c == "QUERY_FAILED" else colour,
                          linewidth=0.4, hatch="//////" if c == "QUERY_FAILED" else None) for c, _, colour, _ in CLASSES]
    ax.legend(keys, [label for _, label, *_ in CLASSES], ncol=5, frameon=False, loc="lower left",
              bbox_to_anchor=(-0.01, 0.99), handlelength=1.0, handleheight=1.0, handletextpad=0.4,
              columnspacing=1.1, fontsize=7.5)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"f3_exposure.{ext}", dpi=300)
    numbers = {name: {**{c: g[c] for c, *_ in CLASSES}, "n": sum(g.values()), "close": sum(g[c] for c in CLOSE)}
               for name, g in data}
    (out / "f3_exposure_numbers.json").write_text(json.dumps(numbers, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps(numbers, ensure_ascii=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
