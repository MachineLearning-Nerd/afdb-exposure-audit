# e432 registration: do close relatives cover the scored part, and how far is coverage from target?

> Registered 2026-12-30 before the script is run. Approved by the human the same day. Code:
> `experiments/e432_overlap_and_coverage.py`, committed with this file.

## A. Overlap of close relatives with the scored residues (12 batches, 400 proteins)

**Why.** Revision 9 says 214 of 400 proteins have a close relative in the training-era PDB, and 200 / 178 if the match
must span 50% / 80% of the *whole* protein. Crystal structures often hold only part of a protein, so the useful
question is whether the relative covers the residues that were scored.

**Data.** Scored positions: the distinct UniProt positions of each protein in the corrected ledger, batches 1-12. Only
accession, entry, chain and position are read, never lDDT or pLDDT. Relatives: the e431 search (MMseqs2 alignments
against 415,492 training-era chains, and the bulk SIFTS file; hashes in `results/e431/release_tables.json`).

**Covered positions of one training-era chain** = positions that SIFTS maps to the same accession in that chain, plus
query positions aligned to a residue (not a gap) in an alignment of at least 95% identity to that chain. SIFTS ranges
can include residues that were not resolved.

**Measure.** For each protein the largest share of its scored positions covered by a *single* training-era chain.

**Groups, fixed now.** Close relative covering most of the scored part: share >= 80%. Part of it: 10% to < 80%.
Little or none: < 10%. The two proteins without a query sequence (A6ZSR0, Q4Q5L3) stay unresolved; their share from
SIFTS alone is reported separately.

**Also reported.** The count at >= 50%; the same with all training-era chains combined; the same for the 881
accession-entry pairs; the three groups for batches 1-4, 5-8 and 9-12.

No hypothesis is tested. All results are reported whichever way they fall. The headline 214 is not redefined.

## B. Coverage of the conformal intervals (batches 1-4, corrected)

**Known before registration.** Mean coverage over seeds 0-199 is 0.8945 / 0.9456, and over seeds 0-2199 about 0.8936 /
0.9453. The registered rule (mean >= target - 3 Monte Carlo standard errors) is met with 200 splits and missed with
2,200, because the error shrinks as splits are added. This part does not re-decide P5. It describes the shortfall.

**Estimate.** Mean coverage over seeds 0-2199, registered splitting and interval code rules.

**Uncertainty across proteins.** Delete-one-protein jackknife: each of the 141 proteins is left out in turn and the
mean coverage recomputed over the same 400 random orderings (ordering s = `default_rng(10000 + s).random(141)`, the
retained proteins sorted by it, then split 50/25/25 with the registered rounding). SE = sqrt((n-1)/n * sum of squared
deviations). Interval: estimate +/- 1.96 SE. Also the 5th to 95th percentile of coverage in single splits.

**Reading fixed now.** If the interval contains the target, the paper says the data cannot tell coverage from the target.
If it lies below, the paper says coverage falls short. In both cases it states that the pass depends on the number of splits.

## Audit and use

An independent recount from the same inputs with separately written code comes before any number enters the paper.
Outputs: `results/e432/`, `docs/e432_results.md`, `docs/audit_e432.md`.
