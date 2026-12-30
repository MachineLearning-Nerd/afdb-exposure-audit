# e431 results: verification of every claim in the leakage paper (revision 8) from the raw files

> Registration `docs/e431_registration.md` (commit d7b12b33, before any verification code). Run 2026-12-30 by a fresh
> Codex agent (gpt-6.3-astra, high) as `hc` child `paper-verify`, both repositories mounted read-only and
> `results/e427/evals` hidden. Its report: `results/e431/work/VERIFY.md`; claim ledger `claims.csv` (651 rows);
> blind stage sealed in `STAGE1.sha256` (22 files, seal checked). Modal: CPU only, 0.0145 USD, nothing left running.
> The findings below were rechecked here with separate code before they were used.

## Outcome against the registered rules

| Part | Result |
|---|---|
| A batches 1-4 scores and coverage | Exact: 117,905 and 123,454 scores, every cell of Tables 2 and 3, all P5 means and thresholds |
| B flow, 12 batches | Exact: 1,999/1,713/789 entries, 881 pairs, 1,698 segments, 400 proteins, 120 isoform exclusions |
| C homology, other program | **214 of 400, the same proteins** (registered range 204-224). No close-status change among the scored; 133 against 131 of the 180 excluded (P0DTC1, P0DTC2; longest matches at >= 95% identity cover 6.9% and 4.2% of the sequence) |
| D templates | 111 / 108 / 256 / 33 confirmed; the bulk SIFTS file resolves none of the 33 |
| E ATLAS | 791 of 868 confirmed; two descriptions corrected (below) |
| F post-2022 census | Confirmed within tolerance; scoring description corrected |
| G published evaluations | Counts, medians and conclusion confirmed; date descriptions corrected. The workbook was checked by hash, not downloaded again |
| H sources | All references exist and match; the quotation is verbatim; CalPro description corrected |
| I release tree | 289/289 and ALL MATCH in a clean offline container |
| J fresh downloads | 195 of 320 byte-identical, 125 differ in content: 30 have dated revisions, 95 have no version evidence and stay **unexplained** (43 only in `msaUrl`, 50 only in mapping coverage, 14co and 14cp in coverage and author numbering) |

Ledger verdicts: 336 confirmed from raw data, 175 from a stored record, 116 from the cited source, 8 wrong,
13 overstated, 3 not checkable. None of the 24 touches a headline number.

## Corrections made in revision 9

1. Post-2022 census: SIFTS segments of a chain were pooled before the identity rule and lDDT, not scored one by one.
   Affects 10ee and 10ef (`experiments/e427_e421_relabel.py`).
2. AlphaFlow test split: the paper of Jing et al. says deposited after 2019-05-01; the released dates are release dates
   and 23 of 82 chains (21 entries) had been deposited by then.
3. Terwilliger et al. sample: the 101 structures run to 2022-06-29, 15 released in June.
4. ATLAS: 943 is the number of UniProt accessions in our mapping, not a count from the archive; five proteins were lost
   to a checksum-format rule; the unreadable record is Q582G4.
5. The 13 entries with chains differing by >= 0.4 are for chains of the same protein (18 if any chains are compared).
6. Post-2022 rows: 24,457 stored rows include one without a valid lDDT and 440 repeated positions.
7. The growth of that census: 12,717 residues from new entries, shared entries 23,885 to 24,814.
8. ESMFold eligibility: 40 of 82 chains, 38 of 80 entries.
9. The 5,000-atom limit was planned; 59 of the 149 reference files at hand exceed it in total atoms.
10. CalPro targets a distance error, not lDDT.
11. The repository keeps the original outcome blocks and the hash of the full evaluation, not the full file.
12. Block 966254 is dated 9 September 2026, 18:15 UTC.
13. "Timestamped" for e428 now says submitted for timestamping. The pending proofs (e428, e430, e431) were completed
    with `ots upgrade` on 2026-12-30.

Not changed: "5-7% of pairs matched by chance". The agent could not find the shift list; it is in the release checker
(chance identity section). The shifts are now listed in Appendix B.2.

## Added to the paper

- The second search and the span of the matches (descriptive, registered as an extra): 200 of 400 (50%) keep a close
  relative if the match spans at least half of the protein, 178 (45%) at 80%. Rule: a same-accession entry counts if
  one SIFTS stretch spans that share, another protein if one alignment at >= 95% identity does.
- Ten further blocks of 200 splits (seeds 200-2199) meet the rule 8 times at 0.90 and 5 times at 0.95. Recomputed
  here with separate code, identical to 1e-12. The registered outcome (seeds 0-199) stays the result of record.

## Notes

- The agent's report swaps two accessions: O51281 is a scored protein and A0ABW9CX80 an excluded one. Totals are right. It also quotes the
  best-identity match of P0DTC1 and P0DTC2 (1.9% and 3.6% of the sequence), not the longest.
- The verification cannot show what AlphaFold2 used in training, reconstruct the September inputs or the selection
  code of the post-2022 census, or prove that no earlier unrecorded look at data took place.
- A second read of the corrections by the same agent (`results/e431/work/CONFIRM.md`) found three wording problems, all
  fixed, and closed 23 of its 24 rows; the last one (release contents) closes with the revision 9 release.
- The 30-pair rule and lDDT were checked from raw files for batches 1-4 only. Batches 5-12 were checked for counts.
