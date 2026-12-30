# e430 audit — PASS-with-notes

All 83 numeric fields in `stats.json`, all 400 scored and 180 excluded records, and all 1,278 template lookups agree. One derived list misstates the evidence. Correct it and clarify the chain counts before publication.

| Measure | Claimed | Recomputed |
|---|---:|---:|
| Enumerated / mapped / scored entries | 1,999 / 1,713 / 789 | 1,999 / 1,713 / 789 |
| Proteins / accession–entry pairs / segments | 400 / 881 / 1,698 | 400 / 881 / 1,698 |
| Corrected 1–4, enumerated / mapped / scored entries | — | 409/365/220 |
| Corrected 1–4, proteins / pairs / segments | — | 141/275/495 |
| Homology, scored | 188/26/143/41/2 | 188/26/143/41/2 |
| Homology, excluded | 114/17/40/9/0 | 114/17/40/9/0 |
| Close relatives by first four-batch block | 88/141, 74/132, 52/127 | 88/141, 74/132, 52/127 |
| Same template entry / named chain / unresolved | 111/108/33 | 111/108/33 |
| Same template, zero accession hits | 9 | **7** |
| Confident errors, original | 34,379/109,064 | 34,379/109,064 |
| Confident errors, corrected | 214/114,468 | 214/114,468 |
| All rows below 0.60, original / corrected | 31.9% / 1.1% | 37,569/117,905 (31.9%) / 1,366/123,454 (1.1%) |
| Isoform exclusions, proteins / chains, 1–12 | 120/918 | 120/915 |
| Same, corrected 1–4 / proteins scored | 32/211 / 0 | 32/211 / 0 |
| Original SIFTS / scored segments | 492/488 | 492/488 |

Homology order is same accession, 95%, 30%, novel, failed. Empty UniProt responses forced QUERY_FAILED for A6ZSR0 and Q4Q5L3 despite 26 and 1 accession hits respectively. The script tests class inequality. Require zero accession hits instead. Retain the registered 214/400 close count and disclose positive evidence for 216. Q4Q5L3 alone changed from SAME_ACCESSION in V2/V2c. The original 87/138 becomes 86/138 on requery.

Only Q9F0J8 was novel with a same-protein template. O55029, Q5UE59 and Q6B856 matched another chain. E4QTC1, Q2G0P5 and Q5B9S0 changed from OTHER to UNRESOLVED since V5. SIFTS lacked 49 entries. Release dates span 1985-11-08 through 2021-02-03 for 1,271 entries, with seven unknown. All models report AlphaFold Monomer v2.0. Availability alone cannot establish use. The original roster retains 45/138 entry matches. The corrected 1–4 roster has 46/141.

The 1,010 isoform failure rows represent 918 distinct accession–entry–chain triples. Chain A in 9yo3, 9yo7 and 9yo9 maps to both P06756 and P13612. Original batches 1–4 had 209 such triples. Selection by date then identifier favored isoforms, with 118 date ties. Canonical records came first for 119 proteins. Q6KC79 lacked one.

C0PF72 chains 9tbo B/D and 9tbp B silently dropped out with reversed bounds (245–220) and scored after correction. Q8DJI1 13ch Y had 27 Cα atoms, below 30.

All 4,810 cached bodies and 400 models verified. Three successful search receipts lack matching retained bodies. Three accession pairs share sequences. All required searches with valid FASTA are represented.
