# e432 results: overlap with the scored residues, and protein-level uncertainty of coverage

> Registration `docs/e432_registration.md` and code `experiments/e432_overlap_and_coverage.py`, both in commit ca6ba812,
> before the run. Run 2026-12-30 on the local CPU, about 100 s. Outputs `results/e432/{overlap,coverage}.json`.

## A. Overlap (400 proteins, 214 with a close relative)

| Best single training-era chain covers | Proteins | Share of 400 |
|---|---|---|
| at least 80% of the scored residues | 210 | 52.5% |
| 10% to under 80% | 0 | 0% |
| under 10% | 4 | 1.0% |

- 204 of the 210 are covered completely; the lowest share is 95.1% (P56528). The count at 50% is also 210, and
  combining all chains changes no group.
- The four are covered at 0%. O60934: older entry 5wqd holds a peptide (423-438), scored 1-326. P09758: 26 residues
  (298-323), scored 32-269. Q13177: a 16-residue peptide and fragments of at most 44 residues (69-136), scored 227-524.
  P9WJK2: another region (676-963), scored 1035-1184.
- Accession-entry pairs: 504 of 881 belong to the 214 proteins; 495 are covered at 80% or more, 9 at 0%.
- By batch of first score: 87 of 141 (batches 1-4), 73 of 132 (5-8), 50 of 127 (9-12); under 10%: 1, 1, 2.
- Unresolved proteins A6ZSR0 and Q4Q5L3: SIFTS alone gives 100% for both.
- Of the 14 matches that span less than half of the whole protein, 10 cover the scored part. The whole-protein figures
  in revision 9 (200 and 178) therefore understate how often the scored region had a close relative.

## B. Coverage (batches 1-4, corrected, 141 proteins, 123,454 residues)

| Level | Mean, 2,200 splits | Jackknife SE | Approximate 95% interval | 5th-95th percentile of single splits |
|---|---|---|---|---|
| 0.90 | 0.8936 | 0.0036 | 0.8866 to 0.9006 | 0.818 to 0.951 |
| 0.95 | 0.9453 | 0.0023 | 0.9408 to 0.9498 | 0.900 to 0.977 |

Registered reading: at 0.90 the data cannot tell coverage from the target; at 0.95 coverage falls short, with the upper
end only 0.0002 below the target. **Superseded by amendment 1 below:** most of these standard errors is noise from using
only 400 random orderings.

### Amendment 1 (`docs/e432_amendment1.md`, commit b834cd29, before its run)

The blind recount reproduced the table above exactly and found that ten different sets of 400 orderings move the
standard error between 0.0032 and 0.0044 at 0.90 and between 0.0019 and 0.0029 at 0.95. Repair: 20 new sets of 400
orderings and a variance built from products between different sets. Output `results/e432/jackknife_noise.json`.

| Level | Mean | Jackknife SE, noise removed | With MCSE of the mean | Approximate 95% interval | First / second ten sets |
|---|---|---|---|---|---|
| 0.90 | 0.8936 | 0.0012 | 0.0015 | 0.8907 to 0.8964 | 0.8913-0.8958 / 0.8902-0.8969 |
| 0.95 | 0.9453 | 0.0009 | 0.0011 | 0.9432 to 0.9473 | 0.9433-0.9473 / 0.9432-0.9474 |

Reading: **coverage falls short of the target at both levels, by about half a percentage point.** The outcome could be
guessed from the recount when the amendment was written; it repairs an estimator and is not a blind test.

Registered P5 rule by number of splits (seeds from 0): met at both levels with 200, missed at both with 400, 600, 800,
1,000 and 2,200. The registered outcome with 200 splits stays on record, and no conclusion is drawn from it.

## Limits

- SIFTS spans can include residues that were not resolved in the older structure, so "covered" means present in the
  older construct or aligned to it, not necessarily visible.
- The registration says only four fields are read for batches 5-12. The script loads whole rows and then uses only
  accession, entry and position. No lDDT or pLDDT value enters the calculation, but the wording was not met literally.
- Best-chain counts are for proteins with a close relative. The other 184 classified proteins have none.
- Overlap was not measured for the 180 excluded proteins or the post-2022 census.
- The jackknife treats proteins as independent and describes these kinds of proteins only. Part B was registered when
  the means and the ten extra sets of splits were already known.
