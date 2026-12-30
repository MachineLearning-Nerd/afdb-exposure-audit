# e430 results: exposure of all 12 census batches

> Registration `docs/e430_registration.md` (commit d9e3b774, timestamped before any query). Run
> 2026-12-30, finished 02:21 UTC, exit 0. Code `experiments/e430_census_exposure.py`. Outputs
> `results/e430/`; response cache `data/e430/` (not committed). 2,316 homology and 2,556 template
> requests. Audit: `docs/audit_e430.md`.

## Primary result (400 proteins)

| homology class (training-era PDB, <= 2018-04-30) | n | share |
|---|---|---|
| SAME_ACCESSION | 188 | 47.0% |
| SEQ95 | 26 | 6.5% |
| SEQ30 | 143 | 35.8% |
| NOVEL (no hit) | 41 | 10.2% |
| QUERY_FAILED | 2 | 0.5% |

Close relative (SAME_ACCESSION or SEQ95): **214 of 400 (53.5%)**.

| template class (AFDB model file) | n | share |
|---|---|---|
| same-protein template | 111 | 27.8% |
| other proteins only | 256 | 64.0% |
| unresolved | 33 | 8.2% |

At the level of the named template chain: 108. All 400 models are AlphaFold Monomer v2.0.
Template releases run from 1985-11-08 to 2021-02-03.

## Secondary

1. **By batch of first scoring.** Close relative: batches 1-4 88/141 (62%), 5-8 74/132 (56%), 9-12
   52/127 (41%). Same-protein template: 46, 36, 29. The share falls, so the batch 1-4 figure in
   revision 7 of the paper (87/138, 63%) is higher than the full-census share. A protein is counted at
   its first appearance; proteins crystallised often would tend to appear early. Not tested.
2. **Agreement.** Homology: 140 of 141 classes equal V2/V2c; Q4Q5L3 is now unresolved. Templates: 135 of
   138 equal V5; E4QTC1, Q2G0P5 and Q5B9S0 are now unresolved because PDBe no longer returns a mapping
   for a template entry.
3. **Cross-table.** Of the 188 SAME_ACCESSION proteins, 102 had a same-protein template, 80 not, 6
   unresolved. Seven classed proteins without a same-accession entry had one. Q9F0J8 is the only protein
   with no hit at >= 30% and a same-protein template.
4. **Excluded proteins (no admitted model), 180:** SAME_ACCESSION 114, SEQ95 17, SEQ30 40, NOVEL 9; close
   relative 131 (73%).
5. **Flow.** 1,999 entries enumerated, 1,713 mapped, 789 scored, 881 accession-entry pairs, 1,698 chain
   segments, 400 proteins. Exclusions are recorded per SIFTS segment: 2,210 no admitted model (2,117
   distinct accession-entry-chain triples), 62 too few C-alpha atoms, 9 too few aligned residues, 2 identity
   rule, 8 no reference file. Batches 1-4, no admitted model: 312 records, 304 triples (original mapping 305
   and 301).

## Found while preparing the analysis (post hoc)

The registered admission rule (`experiments/e420_grammar_validate.py`, `_created_key`: earliest
modelCreatedDate, then lexicographic modelEntityId) selects an isoform model whenever AFDB lists one with
the same creation date, because `AF-X-2-F1` sorts before `AF-X-F1`. The chains then find no model under the
canonical accession. This excluded all 120 proteins with a listed isoform model (918 accession-entry-chain
triples, 915 distinct chains, over 12 batches; 32 proteins, 211 chains in batches 1-4). The earlier explanation in the e429 draft and in
`docs/agent_status/lab.md` ("AFDB returns an isoform model first") is wrong: AFDB lists the canonical model
first in 119 of the 120 stored responses. For 117 the isoform and canonical dates tie; for O00255 and P22455
the isoform model is older; the response for Q6KC79 lists no canonical model. Split of the 180 by cause: tie-break 120, close relative 102
(85%); other 60, close relative 29. With the 120 added back, 316 of 520 (61%) have a close relative, so the
census understates exposure. The same rule excluded 27 ATLAS records (26 proteins).

## Audit notes (docs/audit_e430.md, PASS-with-notes)

- `no_same_accession_but_same_protein_template` in `stats.json` lists nine accessions, but the script tests for
  class != SAME_ACCESSION, so it includes the two QUERY_FAILED proteins. The correct list has **seven**:
  A0A0H2XFD1, A5K9S0, A8J8W0, P0CL55, Q5UE59, Q9F0J8, Q9XB24. The script and output are left as run.
- Counting the two unresolved proteins, which do have same-accession entries, gives 216 of 400 (54.0%). The
  registered primary count stays 214.
- On requery the original 138 proteins give 86 close relatives, not 87 (Q4Q5L3).
- Three successful search receipts have no matching retained response body.
- Two pairs of the 400 accessions share a sequence: P61964/P61965 and P66936/P66937.
- Batches 1-4 under the original mapping: three C0PF72 chains (9tbo B, 9tbo D, 9tbp B) were dropped silently
  because the end of the segment fell back to a label number (range 245 to 220).
- Also confirmed: confident errors 34,379/109,064 (original) and 214/114,468 (corrected).

## Caveats

- The two QUERY_FAILED proteins (A6ZSR0, Q4Q5L3) have 26 and 1 same-accession training-era entries, but
  UniProt now returns an empty sequence for them, so the registered rule leaves them unresolved.
- 49 template entries return HTTP 404 at PDBe (42 of them still have an RCSB record). None of the failures
  was a transient network error. A second launch meant to re-send failed requests was stopped once this was
  clear; it wrote no output, and the files are those of the first run (`results/e430/run1/`).
- Shares describe the proteins this census scored. Hits can be local; no hit does not exclude remote
  homology. A relative or template shows availability, not use.

## What would falsify this

A recomputation from the cached responses that gives different classes, or a search with an alignment
coverage requirement that removes a large part of the close relatives (not run here).
