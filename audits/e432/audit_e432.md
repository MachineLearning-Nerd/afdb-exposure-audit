# Audit of e432 (blind recount, then check of amendment 1)

> Run 2026-12-30 by a fresh Codex agent (gpt-6.3-astra, high) with both repositories read-only and `results/e432`
> hidden. Its numbers were sealed before it opened the script (`results/audit_e432/STAGE1.sha256`). Every protein share,
> pair share and split coverage was then compared here with the registered run: equal to rounding.
> Verdict for both parts: **PASS-with-notes**. All notes on wording were applied to revision 10. The two reports follow
> unchanged.

# Part 1: blind recount

PASS-with-notes

The independent recount agrees with the script’s arithmetic in both parts. One training-era chain covers at least 80% of the scored positions for **210 of 400 proteins**. The registered coverage intervals include 90% and fall just short of 95%, respectively. The latter conclusion changes with the random orderings used for the jackknife. The main reporting issues are the overlap denominators, incomplete pair summaries and uncertainty from those orderings.

## A. Overlap

The corrected ledger contains 450,081 rows, 110,082 distinct accession–position combinations and 251,578 distinct accession–entry–position combinations. I counted each position once within the unit being measured. I combined matching SIFTS ranges and qualifying alignments within each training entry and chain before taking the largest intersection. The pooled version takes the union over all such chains.

I recover the original **214 of 400** proteins with a close relative. For context, the whole-query span check gives **200** at 50% and **178** at 80%. I used the longer of the best inclusive query span and the best per-chain SIFTS union relative to query length for that check. The scored-position result answers a separate question.

I count a searched protein without a qualifying relative as having zero overlap. The registration also supports describing the distribution conditional on having a relative. Both readings are below. “Most” means at least 80%, “part” means 10% to below 80%, and “little” means below 10%. The last column is a subset of “most”. The two unresolved accessions and their pairs stay outside all thresholds.

| Unit and population | Chains | Total | Most | Part | Little | Unresolved | ≥50% | 100% |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Proteins, all | Best one | 400 | 210 | 0 | 188 | 2 | 210 | 204 |
| Proteins, all | Pooled | 400 | 210 | 0 | 188 | 2 | 210 | 205 |
| Proteins with a relative | Best one | 214 | 210 | 0 | 4 | 0 | 210 | 204 |
| Proteins with a relative | Pooled | 214 | 210 | 0 | 4 | 0 | 210 | 205 |
| Pairs, all | Best one | 881 | 495 | 0 | 374 | 12 | 495 | 486 |
| Pairs, all | Pooled | 881 | 495 | 0 | 374 | 12 | 495 | 487 |
| Pairs of proteins with a relative | Best one | 504 | 495 | 0 | 9 | 0 | 495 | 486 |
| Pairs of proteins with a relative | Pooled | 504 | 495 | 0 | 9 | 0 | 495 | 487 |

All classified shares below 10% are zero. Of the 188 proteins in that group, 184 lack a qualifying relative. O60934, P09758, P9WJK2 and Q13177 have relatives covering other positions. The median best share among the 214 is 1. The smallest positive classified protein share is 232/244 (95.08%). Pooling improves only Q2G0X2, from 68/69 to 69/69.

**SIFTS alone for the two missing queries.** A6ZSR0 has 525/525 positions covered by 4wmz_A. Q4Q5L3 has 159/159 covered by 1yf9_A. The pooled shares are also 1. All 12 corresponding pairs have share 1, one pair for A6ZSR0 and eleven for Q4Q5L3. These mappings do not change their unresolved status.

### Batch groups

I counted each accession present in a four-batch window using positions in that window. The alternative assigns each protein to its first window and uses all its positions. In each row, the last four columns restrict the groups to proteins with a relative. The counts are identical for a single best chain and pooled chains.

| Membership | Batches | Total | Most | Part | Little | Unresolved | Close total | Close most | Close part | Close little |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Present | 1–4 | 141 | 87 | 0 | 53 | 1 | 88 | 87 | 0 | 1 |
| Present | 5–8 | 139 | 79 | 0 | 60 | 0 | 80 | 79 | 0 | 1 |
| Present | 9–12 | 145 | 64 | 0 | 80 | 1 | 66 | 64 | 0 | 2 |
| First seen | 1–4 | 141 | 87 | 0 | 53 | 1 | 88 | 87 | 0 | 1 |
| First seen | 5–8 | 132 | 73 | 0 | 59 | 0 | 74 | 73 | 0 | 1 |
| First seen | 9–12 | 127 | 50 | 0 | 76 | 1 | 52 | 50 | 0 | 2 |

Twenty-two proteins occur in multiple windows. Under either membership rule, switching between local and full-ledger positions leaves the group counts unchanged. Only O14641 in batches 1–4 changes share, from 90/90 locally to 95/98 overall. For pairs in the three windows, the counts in order of most, part, little and unresolved are (163, 0, 101, 11), (211, 0, 98, 0) and (121, 0, 175, 1).

## B. Conformal coverage

All 123,454 residues from batches 1–4 passed the filters. I split 141 sorted accessions into 70 for fitting, 35 for calibration and 36 for testing. After each deletion the counts were 70, 35 and 35. I used the fitting median, the ceiling rank of (calibration count + 1) times the level, inclusive endpoints and a pooled test-residue rate. Each split received equal weight in the mean.

| Target | Mean over 2,200 | Target minus mean | Jackknife SE | Mean ± 1.96 SE | Single-split 5th–95th percentiles |
|---|---:|---:|---:|---|---|
| 0.90 | 0.89356836 | 0.00643164 | 0.00358073 | 0.88655013–0.90058660 | 0.81797130–0.95130140 |
| 0.95 | 0.94526662 | 0.00473338 | 0.00229561 | 0.94076722–0.94976601 | 0.90017464–0.97711238 |

The shortfalls are 0.6432 and 0.4733 percentage points. **Under the registered reading**, the data cannot distinguish coverage from 90%. Coverage falls short at 95%. The upper endpoint there misses by only 0.000234. At both levels the pass depends on the number of splits. This recount does not re-decide P5.

| Seeds | Target | Mean | Monte Carlo SE | Target − 3 SE | Rule met |
|---|---:|---:|---:|---:|---|
| 0–199 | 0.90 | 0.89449257 | 0.00288089 | 0.89135733 | Yes |
| 0–199 | 0.95 | 0.94557771 | 0.00170048 | 0.94489857 | Yes |
| 0–2199 | 0.90 | 0.89356836 | 0.00087388 | 0.89737837 | No |
| 0–2199 | 0.95 | 0.94526662 | 0.00051166 | 0.94846501 | No |

I used the sample standard deviation of split rates divided by the square root of the split count. Using the population divisor gives the same decisions. I took linear percentiles over the 2,200 main splits. If “single splits” refers to the 400 common orderings applied to the intact sample, the corresponding ranges are 0.81296970–0.94741539 and 0.90280310–0.97489960. Those 400 full-sample means are 0.89252094 and 0.94474550. I centered deletion deviations on the mean of the 141 leave-one-out estimates (0.89249109 and 0.94468104), and centered the intervals on the 2,200-split estimates.

## Problems by severity

### High — The jackknife is sensitive to simulation noise

Deleting whole proteins and using the same random keys across deletions are sensible choices. They preserve within-protein dependence and reduce variation from unrelated splits. The script implements the registered formula correctly (lines 130–151). But 400 orderings leave substantial noise in the differences between deletions. Deleting one protein can move others between roles. A change in a calibration order statistic can change many test outcomes at once. Protein sizes range from 30 to 17,879 rows, with a median of 501. K7PQ54 alone supplies 14.5% of all rows. The result describes residue-weighted coverage under protein splits.

I checked stability separately from the registered result. For each ordering, I subtracted its mean across deletions from each deletion rate. I summed the 141 sample variances of these centered rates across orderings, divided by 400 and multiplied by 140/141. This estimates the contribution of ordering noise to the squared jackknife SE. It was 0.00001312 and 0.00000475, about 102% and 90% of the observed squared SEs. These are noisy estimates. A value above 100% signals that the components cannot be separated reliably in this run.

In ten consecutive sets of 400 orderings (key seeds 10000–13999, including the registered set), the interval reached 90% in nine sets and 95% in three. The second set alone gives upper endpoints 0.90159047 and 0.95101980. Averaging all 4,000 orderings per deletion gives SEs 0.00152705 and 0.00109200, with upper endpoints 0.89656138 and 0.94740694 at the fixed main means. These checks show why the registered interval is a fragile description of sampling uncertainty across proteins. Report the fixed result with that qualification. A stable population claim would require evidence that ordering noise is small and that the proteins are suitable independent sampling units.

### Moderate — The overlap summary needs explicit denominators and complete pair results

Lines 77–92 restrict the groups to 214 proteins and 504 pairs with relatives, while printing totals of 400 and 881. The batch counts use first appearance and full-ledger positions. Those choices are defensible if labeled. Without labels the groups appear to omit 184 classified proteins and 365 classified pairs, as well as the unresolved cases. The script also drops zero-count categories. It saves only best-chain pair shares and omits explicit pair counts at 50% and pooled pair results. These are reporting omissions under the broader reading of “the same”. The tables above supply them.

### Moderate — The script loads more fields than the registration permits

The shared loader at lines 24–25 deserializes whole rows for all batches. The overlap loop accesses only accession, entry and position, so there is no evidence that outcome values influence the arithmetic. The loader still fails a literal four-field-only read requirement. Use a field projection before deserialization. The independent recount and the post-seal overlap comparison used only the four allowed fields.

### Moderate — The overlap measures sequence correspondence

The defensible claim is that a single training-era chain maps to or aligns with at least 80% of the distinct scored positions in 210 proteins (52.5% of 400, or 98.1% of the 214 with relatives). It would overstate the evidence to claim that 98.1% of the entire sample was covered, that all 214 overlap the scored region, or that 210 proteins were covered end to end. The evidence also cannot establish that the matched residues had resolved coordinates, that the structures were used in training, or that there was memorization or a causal effect on accuracy. Zero overlap is specific to the supplied search, mapping and cutoffs.

SIFTS intervals can include unresolved positions. In 587 of 14,519 relevant rows the lengths of the sequence and structure ranges differ. A non-gap target character also does not demonstrate an observed coordinate. As a sensitivity check, qualifying alignments alone give 208 classified proteins at 80%, and SIFTS alone gives 186. A0A8V0Z8P0 and Q8NFU5 require SIFTS to reach that threshold.

### Lower severity — Edge checks and safeguards

- **Alignment fields and gaps.** All 383,231 records have 13 fields. Both string lengths agree with column 4, ungapped query lengths agree with columns 5–6 inclusive, ends respect column 7, and ungapped target lengths agree with columns 10–11. All target entries have release dates on or before 2018-04-30. Of 160,685 exact ledger-query rows, 21,473 meet the identity cutoff using column 3 divided by column 4, including 30 exactly at 95%. Literal character matches differ from column 3 on 1,146 records overall, 508 for ledger queries and 19 among the qualifying rows. Recounting characters changes no ledger alignment's inclusion. The script correctly advances only on query residues and excludes target gaps. There are 329 qualifying alignments with target gaps and 117 with query gaps. Filling target gaps would change no final protein share here.
- **Numbering.** I used exact accession matches and the stated UniProt numbering without shifting isoforms. No matching suffixed training SIFTS aliases appeared. All scored positions and relevant training SIFTS ranges fit the query lengths where available. Only 370 accessions appear as queries in the hit file. Absence from that file alone does not establish a missing query sequence. As a cross-check on the scored structures, 1,671 of 1,698 accession–entry–chain keys have matching ranges covering all their positions in bulk SIFTS. For 25 keys the entry and chain map to another accession, and two have no mapping. These 27 keys account for 9,396 rows. This limits independent confirmation of numbering. It does not establish an offset or justify reassigning the ledger.
- **Chains and duplicates.** Of 14,248 relevant accession–training-chain keys, 140 have multiple SIFTS rows and 138 gain positions from the union compared with the widest row. There are 186 relevant chains with multiple accessions. The script correctly unions ranges within accession and chain and keeps different accessions separate. Keeping only the widest row would happen to leave the final protein shares unchanged. The ledger has 450,081 distinct accession–entry–chain–position keys. Repeated positions across chains and entries collapse in A, while B retains every eligible row.
- **Rounding and ties.** Lines 74–91 round shares to six decimal places before grouping. No classification changes here. Comparing integer counts before rounding would remove this risk. A tie can change the named winning chain. The two implementations chose different names for 44 proteins with the same maximum share.

## Verification record

I verified all three bulk SHA-256 hashes against the release manifest. The 415,492-chain database size comes from the registration. A hit table cannot independently establish the number of chains searched. I used no network or Modal services. All work stayed in this directory.

I wrote the independent code and sealed `STAGE1.json` before opening `experiments/e432_overlap_and_coverage.py`. Its recorded digest in `STAGE1.sha256` is `28eec1ea2d12be72b887d25a5973024c512e11088f33ee8974810b5bf69da13b`. The seal includes per-protein and per-pair results, local shares, split rates, deletion means, sensitivity checks and source hashes. The post-seal cross-tables and alternative full-sample 400-ordering percentiles are in `postcheck.json`.

I used position bit sets in `overlap.py` and exact counts at the 2,876 observed score values in `coverage.py`. Direct residue sorting agreed on 26 selected runs. Comparing absolute deviations with the radius and testing closed endpoints gave identical main split rates and jackknife SEs.

After sealing, `compare.py` ran the script's calculations serially with local output capture, projected overlap rows and verified hashes. All 400 best and pooled protein shares and 881 best pair shares match at the script's six decimals. Both levels match exactly for all 2,200 split rates, all 141 deletion means, both jackknife SEs and both intervals. See `comparison_overlap.json` and `comparison_coverage.json`.

# Part 2: amendment 1 and the changed sentences

PASS-with-notes

The repair is sound for estimating the jackknife variance of **split-averaged coverage**. “Coverage falls short at both levels, by about half a percentage point” is fair for this analysis. The shortfalls are 0.643 and 0.473 percentage points. Both repaired intervals and both halves separately lie below their targets. The 200-split pass remains the registered outcome.

## Independent numbers

I used the amendment at `b834cd29`, the corrected 123,454 residues from 141 proteins, and my own counting code. I recomputed seeds 0–2199 and all 1,128,000 deletion splits from keys 20000–27999. I saved and hashed `amend_recount.json` and `amend_recount.py` before opening the repair script. All 2,820 pairs of deletion means agree with the release copy at its nine stored decimal places. The full and half-sample SEs and endpoints agree within 1e−14.

| Quantity | 90% target | 95% target |
|---|---:|---:|
| Mean over 2,200 splits | 0.89356836 | 0.94526662 |
| MCSE of that mean | 0.00087388 | 0.00051166 |
| Original 400-ordering SE | 0.00358073 | 0.00229561 |
| Original 95% interval | 0.88655013–0.90058660 | 0.94076722–0.94976601 |
| Plain 8,000-ordering SE | 0.00144670 | 0.00105249 |
| Repaired variance | 1.39663444 × 10⁻⁶ | 8.56711152 × 10⁻⁷ |
| Repaired SE | 0.00118179 | 0.00092559 |
| SE including MCSE | 0.00146979 | 0.00105760 |
| Repaired 95% interval | 0.89068756–0.89644916 | 0.94319373–0.94733951 |
| First ten sets, including MCSE | 0.89129359–0.89584313 | 0.94325932–0.94727391 |
| Last ten sets, including MCSE | 0.89022641–0.89691032 | 0.94316596–0.94736727 |

Conditional on the proteins, each set estimates the same centered vector of deletion effects. Errors within a set can be correlated across deletions. Errors between independent sets have zero expected cross-product. I averaged all 190 distinct set pairs and verified the equivalent calculation by subtracting the estimated ordering variance from the plain jackknife variance. The script's zero floor never binds. Adding the separate 2,200-split Monte Carlo variance is appropriate because the point estimate still uses finitely many splits. The intervals remain approximate and assume independent proteins. At 90% the corrected SE alone changes from 0.000764 to 0.001464 across halves, so the conclusion is more stable than the estimated width.

I checked all 12 diff hunks against manuscript blob `e9534f29`. Among the same 214 proteins with relatives, 210 reach 80%, 204 reach 100%, and four have zero overlap. The minimum positive share is 232/244 (95.08%). The longest qualifying spans for O60934, P09758 and Q13177 are 16, 26 and 44 residues. P9WJK2 matches positions 676–963 across hits, disjoint from 1035–1184 scored. Whole-protein counts are 200 and 178. Table 1 correctly uses 400 as denominator for both new rows. The high-confidence error counts are 34,379/109,064 and 214/114,468.

The 200-, 400- and 2,200-split margins above the rule are respectively (+0.003135, +0.000679), (−0.000437, −0.001267) and (−0.003810, −0.003198). The ten further sets pass eight and five times. Single-split 5th–95th percentiles are 0.817971–0.951301 and 0.900175–0.977112. K7PQ54 supplies 17,879/123,454 rows (14.48%).

The offline release checker passed 317/317 checks in the local working tree (238 recomputed, 54 reconciled, 25 re-read). The numerical claims in the abstract, Table 1, Section 7.5 and Appendices B.3 and B.6 agree at the precision shown.

## Problems and exact replacements

### Appendix B.6, lines 1200–1207

The amendment promises the original intervals. Only the 90% interval appears. The 95% upper endpoint rounds to 0.950 at three decimals, which would obscure the original decision. The plain 8,000-ordering comparison is also absent. Replace from “The version we registered” through “the same reading.”

```tex
The original 400 orderings gave standard errors of 0.0036 and 0.0023.
The intervals were 0.8866--0.9006 and 0.9408--0.9498, so only the
first included its target. An independent recount showed that much
of the estimated variance came from the random orderings.
We registered a repair using 20 new sets of 400 orderings. Within
each set we centred the deletion means on their average. We estimated
the jackknife variance using products of these deviations for the same
protein in different sets, so independent ordering errors cancel in
expectation. With all 8{,}000 orderings the ordinary jackknife gave
standard errors of 0.00145 and 0.00105. The repair gave 0.00118 and
0.00093. Adding the squared MCSEs of the 2{,}200-split means to the
repaired variances gave total standard errors of 0.00147 and 0.00106.
Both intervals fell below their targets in each half of the 20 sets.
```

### Abstract, lines 33–35

Removing “over the aligned region” makes a local match sound like whole-protein identity. A 44-residue match can qualify. Replace the first two sentences of this paragraph.

```tex
Across 12 batches of X-ray entries (September to November 2026),
214 of 400 proteins (54\%) had a close relative by AlphaFold2's training
cutoff, meaning the same protein or a match with at least 95\% identity
over the aligned region. For 210 of the 214, a single training-era chain
mapped or aligned to at least 80\% of the distinct scored positions.
```

### Recommendations table, line 848, and limitations, lines 881–883

“Covered the scored region for 210” implies complete coverage for six proteins with partial overlap. “Checked that hits cover” also suggests confirmation for the whole census. Replace the homology evidence cell and the first sentence about the scope of the check, respectively.

```tex
\rc Of 400 proteins, 214 had a close relative. A single chain covered
at least 80\% of scored positions for 210 and all scored positions for 204.
Another 41 had no hit at $\ge$30\% identity and 2 remained unresolved. \tabularnewline
```

```tex
We assessed how much of the scored region close relatives covered
only in the 12-batch census of 400 proteins. We did not assess overlap
for excluded proteins or the post-2022 census.
```

### Data and code availability, lines 1224–1232

The local release repository has no `paper-rev10` tag or `audits/e432/` report yet. The check counts are verified for the working tree. Some of the 54 reconciliations compare a stored summary with its own records, so describing all 54 as comparisons against the 238 recomputations is inaccurate. Until the tag and report are present, replace the passage from “The version” through “All three reports are included.”

```tex
The revision 10 verification script runs 317 numerical checks.
Of these, 238 recompute values from shipped tables and cached responses,
54 compare stored results with recomputations or with their underlying
records, and 25 compare paper values with stored outputs.
Separately written code reproduced the December exposure counts and,
starting from raw files, the scores and coverage results of batches 1--4.
A third recount checked the overlap with scored residues and the original
and repaired coverage intervals.
```
