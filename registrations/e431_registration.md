# e431 registration: independent verification of every claim in the leakage paper, revision 8

> Registered 2026-12-30, before any verification code is written or run. Requested by the human the same day
> ("with modal's CPU or GPU can we verify all the claims"). Paper: `paper/arxiv/temporal_leakage.tex` at `7e7582d7`.

## Purpose

Earlier checks recompute the paper's numbers from stored tables and cached responses. This one starts further back:
from the raw structure files, from fresh downloads, and from a different search method, with code written from the
paper's own description. It can confirm the paper or find it wrong. It creates no new headline result.

## Who and where

A fresh Codex agent (gpt-6.3-astra, high effort) that took no part in writing, auditing or reviewing the paper, run as
an `hc` child. Both repositories are mounted read-only for it and `results/e427/evals` is hidden. Heavy steps run on
Modal CPU. No GPU: no claim involves running a neural network. Spending cap: 5 USD.

Only public third-party files (PDB, AFDB, PDBe/SIFTS, UniProt, the AlphaFlow split files), the release tree and the
agent's own code go to Modal. The lDDT and pLDDT values of batches 5-12 and the Terwilliger et al. workbook stay local.

## Parts

| Part | Claim group | Independent route |
|---|---|---|
| A | Tables 2 and 3, Figures 1 and 2, Sections 7.1-7.5 | New parser, pairing and C-alpha lDDT from raw files, both mappings, batches 1-4; new coverage code on those scores |
| B | Section 4 and Appendix B.1 flow and exclusions, batches 1-12 | Pairing and admission from raw files. For batches 5-12 counts only |
| C | Homology exposure (Table 1, 6.1; 6.3 groups; 6.4) | Local MMseqs2 search against training-era PDB sequences built from PDB bulk files, not the RCSB search service |
| D | Template exposure (Table 1, 6.2, B.3) | New ModelCIF parser on the 400 files; SIFTS bulk file, not the per-entry service |
| E | ATLAS (Section 5, B.1) | ATLAS list, PDB bulk release dates |
| F | Post-2022 census (6.3, 7.4, B.5) | New scoring from raw files; bootstrap |
| G | Published evaluations (6.4, B.4) | AlphaFlow split files and the authors' workbook, downloaded again |
| H | Statements about other work, databases, cutoffs and dates | Read the cited source; check each reference; check timestamps and git history |
| I | Release tree | Installed and run in a clean container |
| J | Stored raw files are authentic | Fresh download of a random sample of at least 300 files (seed 431), compared by hash, then by content |

## What counts as agreement, fixed now

1. From the stored raw files (A, B, D classes given the same mappings, E, F, G counts): **exact** for counts,
   +/- 0.0001 for lDDT values and coverage means, printed precision for percentages. Bootstrap and permutation
   results: same conclusion, endpoints within 0.005 (lDDT), 0.3 (pLDDT points) or 0.05 A.
2. Part C uses a different search program, so classes may differ. The claim "214 of 400" is supported if the independent
   count of close relatives lies within 204-224. Every protein whose close / not close status differs is listed and
   explained. Outside that range, or with unexplained differences, the claim is reported as **not confirmed**.
3. Current downloads can differ from the stored ones because databases change. A difference is drift only if a source
   record (version, date) shows it; otherwise it is unexplained.
4. Every factual sentence of the paper gets one verdict: confirmed from raw data; confirmed from a stored record only;
   confirmed from the cited source; cannot be checked (with the reason); overstated; wrong.

## Descriptive extra (not a claim of the paper)

Part C also counts close relatives whose alignment covers at least 50% and at least 80% of the query sequence, because
`docs/e430_results.md` names this as something that could weaken the result and it was never run.

## Limits

No pLDDT-conditional coverage for the census, and for batches 5-12 no lDDT summary and no link between lDDT and
exposure (e429 may still use them). The registered evaluation of October stays the result of record; this
recomputation does not replace it. The agent changes nothing in the paper; corrections are decided afterwards.

## Outputs

`results/e431/` (agent's workspace `work/`), `docs/e431_results.md`.
