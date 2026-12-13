# Pilot mouse lift: hg38 to mm39

## Required genome verification

This step requires only hg38 and mm39. Each uses the unchanged twoBitInfo, per-contig sizes, total bases, stable-file, and publisher MD5 checks. Other species are not inspected.

| Assembly | Sequences observed / UCSC | Bases observed / UCSC | MD5 observed / UCSC | Result |
| --- | ---: | ---: | --- | --- |
| hg38 | 455 / 455 | 3209286105 / 3209286105 | dcc3ea27079aa6dc3f9deccd7275e0f8 / dcc3ea27079aa6dc3f9deccd7275e0f8 | PASS |
| mm39 | 61 / 61 | 2728222451 / 2728222451 | db2e9ace19fb84697ff1c5a4c709599d / db2e9ace19fb84697ff1c5a4c709599d | PASS |

## Pilot and minMatch sweep

Input: **390 canonical chr8 elements**; expected 200 bp hg38 intervals, no contrast elements. The pilot BED is checked against the verified hg38 CSV before lifting.

| minMatch | Lifted / input | Lift rate | Median target width (bp) | Width outside 160–240 bp (>20% change) | Within 160–240 bp |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.95 | 63 / 390 | 16.15% | 205 | 7 | 56 |
| 0.5 | 227 / 390 | 58.21% | 189 | 64 | 163 |
| 0.2 | 247 / 390 | 63.33% | 185 | 82 | 165 |
| 0.1 | 252 / 390 | 64.62% | 184 | 87 | 165 |

Only -minMatch changes; -multiple is never enabled. All lifted intervals are counted, including those outside the width band. Exactly 160 or 240 bp is a 20% change and is not counted as greater than 20%. minMatch measures the fraction of source bases remapped, not nucleotide identity. [UCSC explanation](https://groups.google.com/a/soe.ucsc.edu/g/genome/c/YbyOe7AEXj4).

## Recommendation and final run

Chosen **MINMATCH_CROSS_SPECIES = 0.5**.

Recommend 0.5 for this mouse pilot: 227/390 map (58.21%), with 163 spans within 160–240 bp and 64 outside. At 0.95 only 63 map (56 within the band). Lowering 0.5 to 0.2 gains 21 IDs but loses one as duplicated (net +20), with only two additional in-band spans, while the out-of-band count rises from 64 to 82. Lowering 0.2 to 0.1 adds five mappings, all out of band (87 total); the in-band count remains 165. Thus 0.5 captures most of the width-stable coverage without the extra span distortion of 0.2/0.1. All 227 mappings are retained and flagged; this choice does not certify mapping accuracy or motif retention.

This is a mouse-pilot starting policy, not a validated optimum for every species. Width stability does not establish orthology or motif retention; future classification must retain mapping uncertainty.

Final lift: **227/390 (58.21%)**; failed: **163**. Sum equals input: **PASS**.

| Unmapped reason (verbatim category) | Elements |
| --- | ---: |
| Deleted in new | 130 |
| Partially deleted in new | 33 |

Mapped BED: `data/processed/pilot_mouse/final/lifted.mm39.bed`.
Unmapped BED: `data/processed/pilot_mouse/final/unmapped.hg38.bed`.
All inputs, mapped coordinates, width flags, and failure reasons: `data/processed/pilot_mouse/final/element_audit.csv`. No length filtering or sequence/motif classification is performed here.

## Provenance and reproduction

Chain: [hg38ToMm39.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToMm39.over.chain.gz); local MD5 `5256809040d3ac932a53d16c7b3979b6`.
Pilot BED MD5: `adddd7523ac5c50bd491d71230d5a628`.
Download provenance is appended to data/README.md. Each sweep directory retains mapped/unmapped BEDs, a log containing the exact command, and a full per-element audit. `sweep.csv` preserves all measured summaries.

Run `make pilot-mouse` offline. It rebuilds the hg38 pilot, verifies hg38/mm39, runs all four thresholds, and repeats the configured threshold for the final outputs. The final outputs are asserted identical to that sweep entry. No downloads occur.
