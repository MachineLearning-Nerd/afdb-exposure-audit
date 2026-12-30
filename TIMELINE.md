# Timeline of the census, the correction and the analyses

This table was in Appendix A of the paper up to revision 10. All dates are in 2026.
Events within a day are in order, except that exposure analyses come last for that day.
Section numbers refer to the paper. The registrations and their timestamp proofs are in `registrations/`.

| Date | Event |
|---|---|
| 9 Sep | Census design, analysis code and predictions registered. The OpenTimestamps proof is anchored in a Bitcoin block of that day (18:15 UTC). |
| 10 Sep | Two amendments shortened batch 1 to 48 h and fixed the code that starts each batch. |
| 11 Sep | Census began at T0 (2026-09-11 00:00 UTC) with eligibility based on later releases and earlier AFDB version 6 creation dates. |
| 4–5 Oct | Coverage test failed at both levels after batch 4. |
| 7 Oct | A post hoc check traced K7PQ54's low lDDT in 9qj6 to the numbering error. Collection paused. |
| 7 Oct | An unregistered preliminary calculation with an early correction gave mean coverage of 0.898 at 0.90 and 0.947 at 0.95. |
| 7 Oct | Corrected mapping, rerun protocol and correction notice registered. |
| 7 Oct | Rescoring used stored files with both mappings for batches 1–4 and fresh downloads with the corrected mapping for the post-2022 census. |
| 7 Oct | Independent check of the correction and both rescoring analyses. |
| 7 Oct | Plan written for training and homology analyses (Sections 5 and 6.1). Homology searches run. |
| 8 Oct | Addenda written and timestamped for extended homology, templates, associations and numbering checks. Analyses run (Sections 6.2, 6.3 and 7.3). |
| 9 Oct | A second parser checked the mapping across all 495 chain segments. |
| 9 Oct | The registered rerun passed both thresholds on corrected lDDT values. |
| 9 Oct | Two independent implementations reproduced the rerun. |
| 11 Oct | Collection resumed with batch 5. |
| Nov | Isoform exclusions noticed. The registered admission rule stayed in place. |
| 29 Nov | Processing finished for batches 11 and 12. Batch 11 ran one week late with its release window unchanged. |
| 30 Dec | Isoform exclusions traced to our model selection rule. |
| 30 Dec | Descriptive count of confident errors in batches 1–4 under both mappings. |
| 30 Dec | Full census exposure analysis registered before fresh queries for the 400 scored and 180 excluded proteins. |
| 30 Dec | Verification of the paper registered and run with newly written code, including a replay of batches 1–4 from raw files, the second homology search and the further coverage splits. |
| 30 Dec | Overlap of close relatives with the scored residues and uncertainty of coverage across proteins registered, then calculated. Uncertainty estimate repaired after an independent recount. |

Batch 11 ran late under the rule for missed batches in `registrations/e427_registration.md`
(section 4.6), registered on 7 October. The plan for the analyses of 7 and 8 October and its
addenda are in `registrations/verification/`. The analyses of 30 December are registered in
`registrations/e430_registration.md` (full census), `registrations/e431_registration.md` (verification) and
`registrations/e432_registration.md` with `registrations/e432_amendment1.md` (overlap and coverage). The count of confident errors, the 2,000
further coverage splits and the split of the excluded proteins by cause were not registered.
