# e430 registration: exposure of all 12 census batches (homology and template channels)

> Status: REGISTERED 2026-12-30, written BEFORE any e430 query was sent. E-number
> allocated by main (e429 is proposed for a different study in
> `docs/e429_registration_DRAFT.md` and is left to it). Requested by the human for
> revision 8 of the leakage paper, which so far reports exposure for batches 1-4 only.
> Descriptive: no hypothesis test. No lDDT, pLDDT or coverage value is read.

## 1. Question

What share of the proteins scored in the completed preregistered census (e422,
corrected ledger e427, batches 1-12, releases after 2026-09-11 and up to
2026-11-29) had a relative in the training-era PDB, and what share of their AFDB
models was given a same-protein template? The paper reports 87/138 (homology) and
45/138 (templates) for the original batch 1-4 roster.

## 2. Known before registration (disclosure)

- Batch 1-4: classes of the 138 original proteins (V2) and of the 3 proteins added
  by the corrected mapping (V2c); template classes of the 138 (V5).
- Operational counts for batches 1-12, recounted today without reading labels:
  1,999 enumerated entries, 1,713 with a parsed mapping, 789 scored entries, 881
  accession-entry pairs, 1,698 chain segments, 400 proteins. All 400 have exactly
  one stored AFDB model file.
- Known roster bias: for some accessions the AFDB metadata call returned an isoform
  record first, so the canonical chains were excluded as E422_ABSENT_FROM_SNAPSHOT
  (e429 draft, section 2: 104 accessions, 792 chains over batches 2-10).
- No exposure class or template list of any protein first scored in batches 5-12
  has been looked at. No class of any excluded protein has been looked at.

## 3. Data

- Roster R12: unique `accession` over the rows of
  `results/e427/batches/e422_batch{01..12}_checkpoint.json`. Only the fields
  accession, entry and chain are read. Expected size 400.
- First batch of a protein = lowest batch index in which it is scored.
- Excluded set X: accessions named in `exclusions.triple_failures` with code
  E422_ABSENT_FROM_SNAPSHOT in any batch and not in R12.
- AFDB model files: `results/e422/raw/`, located through the checkpoint receipts;
  SHA-256 must equal the receipt.

## 4. Method (frozen; same rules as the paper)

- **Homology.** `exposure()` and `uniprot_seq()` imported unchanged from
  `paper/arxiv/verification/v2_prior_exposure.py` (SHA-256 recorded). Canonical
  UniProt sequence; RCSB entries released <= 2018-04-30; SAME_ACCESSION > SEQ95 >
  SEQ30 > NOVEL; E-value <= 0.1; no coverage threshold. Close relative =
  SAME_ACCESSION or SEQ95. Any failed query -> QUERY_FAILED, reported, never NOVEL.
- **Templates.** `parse_cif`, `sifts`, `rcsb`, `same` imported unchanged from
  `v5_templates.py`. SAME_ACC if any template entry has a chain mapped to the
  accession; UNRESOLVED if none does and a SIFTS lookup failed; OTHER; NONE.
  Secondary: the same at the level of the named template chain. Model software and
  the latest template release date are recorded.
- All queries are sent fresh into `data/e430/` (a new cache), so batches 1-4 are
  re-queried rather than copied.

## 5. Reported quantities

Primary: homology class counts and template class counts over R12.
Secondary (descriptive):
1. The same counts for proteins first scored in batches 1-4, 5-8 and 9-12.
2. Agreement of the re-queried classes with V2/V2c (141 proteins) and V5 (138).
3. Cross-tabulation of homology and template class; proteins with no training-era
   relative at >= 30 % but a same-protein template.
4. Homology classes of X, to show in which direction the exclusion could move the
   primary share. X has no accepted model, so no template class.
5. Census flow by stage and exclusion counts by code.

## 6. Reading rules

- Shares describe the proteins this census scored. They are not estimates for all
  proteins, and "none found" does not exclude remote homology.
- A relative or template shows availability, not use, and says nothing about accuracy.
- Whatever the 12-batch share is, it is reported next to the batch 1-4 share. The
  numbering-error analysis stays on batches 1-4, where it was found.

## 7. Compute, outputs, audit

About 400 x 4 + |X| x 4 + template lookups, cached, CPU only. Code
`experiments/e430_census_exposure.py`; outputs `results/e430/`; results
`docs/e430_results.md`; independent recomputation from the cached responses and raw
model files with separately written code, `docs/audit_e430.md`, before any number
enters the paper.
