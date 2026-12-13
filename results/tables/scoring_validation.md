# Motif scoring and activity-sign validation

**User override for continuous analysis (2026-11-25):** The Figure 2B binary silencer labels could not be reproduced, but this project does not consume those labels. Continuous activities are exact against GEO including missingness, and all 7,005 available published canonical scores match. Repression is the same-cell, same-enhancer NegCtrl median minus activity; enhancers remain separate. The binary-label finding remains an explicit limitation.

The binary-label audit below is retained. Its blocking verdict and exit-code description apply to the original binary-label requirement; the recorded override permits continuous analysis and a successful audit rerun exits 0. Scoring/sign failures still stop execution.

**Correctness gate: FAIL / STOP. No gate metrics were computed or authorized by this audit.**

**Verdict: the threshold does not establish the requested published-FDR repressor separation in our data. The available activity-test labels do not reproduce the published silencer set.**

Scoring and the direction of activity pass. The blocking issue is the repression-label/null definition, not evidence for a score-scale mismatch. Diagnostic enrichment below is not a validated silencer classification.

## Expected versus observed

- Canonical cores: expected 8,436; observed 8,436; missing scores 0.

- Published score agreement: expected exact agreement; observed 7,005/7,005 exact matches (maximum absolute difference 0), including 336 native chr8 sites (333 in the current hg38 chr8 pilot). 1,431 recomputed sites have no published canonical-position hit for a direct score comparison; their scores are measured by uncensored FIMO, not filled with zero.

- Fixed threshold: expected 20.86; observed configuration 20.86; not fitted or adjusted.

- Sign: expected canonical median < no-motif median in each cell; observed PASS in all four.

- Repression labels: expected published Figure 2B totals; observed mismatch:

| population | expected_published_repressors | observed_negative_padj_calls |
| --- | --- | --- |
| motif | 2657 | 1755 |
| noMotif | 486 | 341 |

## Source and sign evidence

All four GEO WGREST tables were loaded, including controls, scrambled constructs and variants. The authors' processed result tables supply padj, which GEO/Table S6 omit. Their activities match GEO exactly, including missingness:

| cell_type | expected_rows | observed_rows | identical_activities_including_NA |
| --- | --- | --- | --- |
| GM12878 | 139325 | 139325 | 139325 |
| HepG2 | 139325 | 139325 | 139325 |
| K562 | 139325 | 139325 | 139325 |
| SK-N-SH | 139325 | 139325 | 139325 |

The author pipeline explicitly contrasts cellular RNA with DNA, applies a shared-background normalization based on En02 plus negative-control sequences, and reruns the DESeq Wald test. Lower log2FoldChange means lower reporter activity. It does NOT mean that every repressing element must have log2FoldChange < 0: active enhancer baselines remain above zero. Repression relative to a matched enhancer requires its own reference comparison. No signs, zeros or normalization offsets were changed in this audit.

Element-level activity below is the median of available enhancer-context log2FoldChange values within each cell, followed by the requested population statistics. Enhancers are distinct contexts, not biological replicates. All means/medians and percentiles use observed values only; all includes every WGREST population (not the separate benchmark/noncanonical libraries). Units: log2 normalized RNA/DNA activity. Percentiles use linear interpolation.

| cell_type | population | n_elements | n_measured | n_missing | median | p05 | p95 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GM12878 | all | 27865 | 26362 | 1503 | 2.199654 | 0.784852 | 3.936885 |
| GM12878 | motif | 8436 | 7943 | 493 | 2.096113 | 0.647123 | 3.954869 |
| GM12878 | noMotif | 4430 | 4215 | 215 | 2.297419 | 1.128488 | 3.798498 |
| GM12878 | NegCtrl | 506 | 480 | 26 | 1.915575 | 0.747610 | 2.858346 |
| HepG2 | all | 27865 | 26362 | 1503 | 2.816341 | 0.551728 | 5.260707 |
| HepG2 | motif | 8436 | 7943 | 493 | 2.670227 | 0.252695 | 5.323088 |
| HepG2 | noMotif | 4430 | 4215 | 215 | 3.052135 | 1.390285 | 5.094760 |
| HepG2 | NegCtrl | 506 | 480 | 26 | 2.421405 | 1.258115 | 3.450780 |
| K562 | all | 27865 | 26362 | 1503 | 3.424297 | 0.605701 | 6.493799 |
| K562 | motif | 8436 | 7943 | 493 | 3.262147 | 0.321804 | 6.514978 |
| K562 | noMotif | 4430 | 4215 | 215 | 3.543414 | 1.222581 | 6.191780 |
| K562 | NegCtrl | 506 | 480 | 26 | 2.965451 | 1.011243 | 4.800440 |
| SK-N-SH | all | 27865 | 26362 | 1503 | 3.125894 | 0.562669 | 5.942938 |
| SK-N-SH | motif | 8436 | 7943 | 493 | 2.919420 | 0.248613 | 5.990817 |
| SK-N-SH | noMotif | 4430 | 4215 | 215 | 3.315766 | 1.381205 | 5.597695 |
| SK-N-SH | NegCtrl | 506 | 480 | 26 | 2.799779 | 1.391627 | 4.186022 |

### Enhancer-context sign check (no pooling across cell types)

| cell_type | enhancer | motif_median | noMotif_median | NegCtrl_median |
| --- | --- | --- | --- | --- |
| GM12878 | En02 | 0.185838 | 0.466989 | 0.014298 |
| GM12878 | En09 | 2.107422 | 2.286143 | 1.892026 |
| GM12878 | En11 | 0.694839 | 0.920336 | 0.474021 |
| GM12878 | En19 | 2.689042 | 2.991085 | 2.598984 |
| GM12878 | En21 | 3.141381 | 3.259034 | 2.918890 |
| HepG2 | En02 | 0.141470 | 1.005624 | 0.104707 |
| HepG2 | En09 | 3.383296 | 3.486785 | 2.800232 |
| HepG2 | En11 | 0.692343 | 1.452683 | 0.649343 |
| HepG2 | En19 | 2.658798 | 3.096019 | 2.371066 |
| HepG2 | En21 | 4.889550 | 4.960134 | 4.447825 |
| K562 | En02 | 0.054751 | 0.612996 | -0.021521 |
| K562 | En09 | 4.847222 | 4.886578 | 4.324276 |
| K562 | En11 | 1.364742 | 1.791075 | 1.189258 |
| K562 | En19 | 3.167282 | 3.414903 | 2.654989 |
| K562 | En21 | 5.997735 | 5.951558 | 5.236414 |
| SK-N-SH | En02 | -0.316784 | 0.419728 | 0.019782 |
| SK-N-SH | En09 | 3.978338 | 4.062941 | 3.403238 |
| SK-N-SH | En11 | 0.632203 | 1.160980 | 0.722148 |
| SK-N-SH | En19 | 2.886716 | 3.371662 | 2.715021 |
| SK-N-SH | En21 | 5.896325 | 5.882676 | 5.349708 |

## Why the published repression FDR is not verified

The article reports 1% FDR repression in at least one cell/enhancer combination, but the retrieved results' padj belongs to a shared-background activity test. The inspected public analysis notebooks do not supply the Figure 2B matched-enhancer silencer-call procedure or its per-element labels. Neither Table S6 nor GEO includes those labels. Using negative activity and supplied padj ≤0.01 is an auditable diagnostic, but does not recover the reported totals and is not substituted for the missing repression labels. No new FDR calculation or threshold tuning was used to force agreement.

The published 20.86 is an average breakpoint in native-versus-scrambled motif contribution across 18 responsive cell/enhancer combinations (reported range 19.0–21.9). It is not a guaranteed discontinuity in the binary repression fraction after enhancer aggregation. No step in that different endpoint would not, by itself, contradict exact per-site score agreement.

## Joins and missingness

Scores use all published native oligos, including elements excluded by hg38 conversion; this avoids conditioning an assay reproduction on genome lift success. Joins use exact native element IDs and the existing explicit Table S2 alias resolver, never coordinates guessed from IDs.

| cell_type | expected_canonical | observed_canonical | scores_present | measured_with_score | all_activity_missing | unmatched_ids | measured_without_FDR | missing_activity_contexts | measured_contexts_without_FDR |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GM12878 | 8436 | 8436 | 8436 | 7943 | 493 | 0 | 0 | 4924 | 38 |
| HepG2 | 8436 | 8436 | 8436 | 7943 | 493 | 0 | 0 | 4924 | 38 |
| K562 | 8436 | 8436 | 8436 | 7943 | 493 | 0 | 0 | 4924 | 38 |
| SK-N-SH | 8436 | 8436 | 8436 | 7943 | 493 | 0 | 0 | 4924 | 38 |

The 493 elements without activity lack fitted values in every source enhancer context. The source tables do not supply a per-row rejection reason; the paper describes barcode/DNA-count filters, but an individual cause cannot be assigned from missingness alone.

Every canonical element/cell pair and exclusion reason is retained in element_audit.csv. Missing activity in all five contexts is excluded only from measured-activity summaries; it is not a non-repressor. Missing adjusted p-values are excluded from call denominators. An element with at least one available FDR test contributes once; any observed negative significant context gives a diagnostic call. Incomplete contexts are counted, and a negative diagnostic result is only 'not detected in available contexts'. This any-context summary does not establish an element-level 1% FDR after combining tests.

## Fixed above/below split: diagnostic calls only

The requested **published repressing fraction is NA (not verified)** throughout. diagnostic_fraction is the explicitly different available quantity: fraction of tested elements with log2FoldChange <0 and supplied padj ≤0.01 in at least one enhancer context. n_measured and n_testable state both denominators; no missing value is scored as zero.

| cell_type | group | n_elements | n_measured | n_testable | n_diagnostic_calls | median_activity | diagnostic_fraction | published_repressing_fraction | n_incomplete_contexts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GM12878 | below | 6207 | 6207 | 6207 | 197 | 2.264090 | 0.031738 | NA | 1037 |
| GM12878 | at_or_above | 1736 | 1736 | 1736 | 61 | 1.318320 | 0.035138 | NA | 402 |
| HepG2 | below | 6207 | 6207 | 6207 | 433 | 2.952510 | 0.069760 | NA | 1037 |
| HepG2 | at_or_above | 1736 | 1736 | 1736 | 635 | 1.435815 | 0.365783 | NA | 402 |
| K562 | below | 6207 | 6207 | 6207 | 71 | 3.629260 | 0.011439 | NA | 1037 |
| K562 | at_or_above | 1736 | 1736 | 1736 | 138 | 1.753892 | 0.079493 | NA | 402 |
| SK-N-SH | below | 6207 | 6207 | 6207 | 435 | 3.260308 | 0.070082 | NA | 1037 |
| SK-N-SH | at_or_above | 1736 | 1736 | 1736 | 577 | 1.563206 | 0.332373 | NA | 402 |

### Shape near 20.86

The fixed local comparison is [18.86,20.86) versus [20.86,22.86); these windows were not searched for a favorable result. The Fisher tests are descriptive, two-sided and unadjusted; they do not identify a breakpoint or repair the missing silencer labels.

| cell_type | n_below_2_units | fraction_below | n_above_2_units | fraction_above | difference_pp | fisher_two_sided_p |
| --- | --- | --- | --- | --- | --- | --- |
| GM12878 | 449 | 0.044543 | 444 | 0.040541 | -0.400289 | 0.868671 |
| HepG2 | 449 | 0.138085 | 444 | 0.184685 | 4.660005 | 0.068559 |
| K562 | 449 | 0.017817 | 444 | 0.027027 | 0.920966 | 0.375530 |
| SK-N-SH | 449 | 0.178174 | 444 | 0.200450 | 2.227673 | 0.442028 |

**Observed shape:** GM12878 stays near a low background fraction across the score range; HepG2 and SK-N-SH rise broadly with increasing score, and K562 rises more modestly at high scores. There is no clear abrupt step exactly at 20.86 in this diagnostic endpoint. Across the fixed neighboring windows, all four unadjusted Fisher p-values exceed 0.05; this does not prove absence of a biological transition. The broad above/below enrichment in three cells is not a substitute for validating the published repression calls.

## Bins (width 1.0, anchored to the observed minimum)

Score range: -4.55102 to 33.65310. Intervals are [left,right); the final interval extends beyond the maximum. Empty bins remain present with n=0 and fraction/median NA. n_elements counts measured canonical elements with a score, without counting enhancer contexts as separate elements.

### GM12878

| bin_left | bin_right | n_elements | n_measured | n_testable | n_diagnostic_calls | median_activity | diagnostic_fraction | published_repressing_fraction | n_incomplete_contexts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| -4.551020 | -3.551020 | 1 | 1 | 1 | 0 | 4.059325 | 0.000000 | NA | 0 |
| -3.551020 | -2.551020 | 3 | 3 | 3 | 0 | 3.093226 | 0.000000 | NA | 1 |
| -2.551020 | -1.551020 | 10 | 10 | 10 | 1 | 3.027138 | 0.100000 | NA | 1 |
| -1.551020 | -0.551020 | 46 | 46 | 46 | 0 | 2.401296 | 0.000000 | NA | 4 |
| -0.551020 | 0.448980 | 102 | 102 | 102 | 3 | 2.565254 | 0.029412 | NA | 12 |
| 0.448980 | 1.448980 | 246 | 246 | 246 | 8 | 2.445380 | 0.032520 | NA | 35 |
| 1.448980 | 2.448980 | 332 | 332 | 332 | 5 | 2.430258 | 0.015060 | NA | 50 |
| 2.448980 | 3.448980 | 364 | 364 | 364 | 10 | 2.425438 | 0.027473 | NA | 46 |
| 3.448980 | 4.448980 | 427 | 427 | 427 | 14 | 2.378476 | 0.032787 | NA | 58 |
| 4.448980 | 5.448980 | 437 | 437 | 437 | 8 | 2.440144 | 0.018307 | NA | 58 |
| 5.448980 | 6.448980 | 431 | 431 | 431 | 19 | 2.407387 | 0.044084 | NA | 58 |
| 6.448980 | 7.448980 | 431 | 431 | 431 | 9 | 2.502013 | 0.020882 | NA | 64 |
| 7.448980 | 8.448980 | 434 | 434 | 434 | 15 | 2.356954 | 0.034562 | NA | 70 |
| 8.448980 | 9.448980 | 387 | 387 | 387 | 13 | 2.327166 | 0.033592 | NA | 48 |
| 9.448980 | 10.448980 | 309 | 309 | 309 | 7 | 2.286269 | 0.022654 | NA | 49 |
| 10.448980 | 11.448980 | 291 | 291 | 291 | 9 | 2.264810 | 0.030928 | NA | 43 |
| 11.448980 | 12.448980 | 244 | 244 | 244 | 6 | 2.120860 | 0.024590 | NA | 53 |
| 12.448980 | 13.448980 | 211 | 211 | 211 | 7 | 2.170690 | 0.033175 | NA | 37 |
| 13.448980 | 14.448980 | 193 | 193 | 193 | 11 | 2.231931 | 0.056995 | NA | 44 |
| 14.448980 | 15.448980 | 174 | 174 | 174 | 7 | 2.085859 | 0.040230 | NA | 47 |
| 15.448980 | 16.448980 | 200 | 200 | 200 | 9 | 2.031896 | 0.045000 | NA | 42 |
| 16.448980 | 17.448980 | 200 | 200 | 200 | 6 | 1.952482 | 0.030000 | NA | 41 |
| 17.448980 | 18.448980 | 200 | 200 | 200 | 8 | 1.954818 | 0.040000 | NA | 52 |
| 18.448980 | 19.448980 | 217 | 217 | 217 | 7 | 1.922901 | 0.032258 | NA | 55 |
| 19.448980 | 20.448980 | 213 | 213 | 213 | 7 | 1.843284 | 0.032864 | NA | 48 |
| 20.448980 | 21.448980 | 238 | 238 | 238 | 12 | 1.858486 | 0.050420 | NA | 58 |
| 21.448980 | 22.448980 | 215 | 215 | 215 | 12 | 1.741571 | 0.055814 | NA | 63 |
| 22.448980 | 23.448980 | 217 | 217 | 217 | 3 | 1.508790 | 0.013825 | NA | 47 |
| 23.448980 | 24.448980 | 199 | 199 | 199 | 8 | 1.446908 | 0.040201 | NA | 57 |
| 24.448980 | 25.448980 | 177 | 177 | 177 | 5 | 1.332338 | 0.028249 | NA | 41 |
| 25.448980 | 26.448980 | 189 | 189 | 189 | 6 | 1.220638 | 0.031746 | NA | 38 |
| 26.448980 | 27.448980 | 184 | 184 | 184 | 5 | 1.182182 | 0.027174 | NA | 45 |
| 27.448980 | 28.448980 | 137 | 137 | 137 | 5 | 0.995190 | 0.036496 | NA | 30 |
| 28.448980 | 29.448980 | 135 | 135 | 135 | 9 | 1.032889 | 0.066667 | NA | 14 |
| 29.448980 | 30.448980 | 72 | 72 | 72 | 3 | 0.876503 | 0.041667 | NA | 17 |
| 30.448980 | 31.448980 | 45 | 45 | 45 | 0 | 1.026460 | 0.000000 | NA | 10 |
| 31.448980 | 32.448980 | 23 | 23 | 23 | 1 | 0.919018 | 0.043478 | NA | 1 |
| 32.448980 | 33.448980 | 6 | 6 | 6 | 0 | 0.869657 | 0.000000 | NA | 1 |
| 33.448980 | 34.448980 | 3 | 3 | 3 | 0 | 0.937606 | 0.000000 | NA | 1 |

### HepG2

| bin_left | bin_right | n_elements | n_measured | n_testable | n_diagnostic_calls | median_activity | diagnostic_fraction | published_repressing_fraction | n_incomplete_contexts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| -4.551020 | -3.551020 | 1 | 1 | 1 | 0 | 5.064245 | 0.000000 | NA | 0 |
| -3.551020 | -2.551020 | 3 | 3 | 3 | 0 | 3.804443 | 0.000000 | NA | 1 |
| -2.551020 | -1.551020 | 10 | 10 | 10 | 1 | 4.343729 | 0.100000 | NA | 1 |
| -1.551020 | -0.551020 | 46 | 46 | 46 | 4 | 3.439709 | 0.086957 | NA | 4 |
| -0.551020 | 0.448980 | 102 | 102 | 102 | 4 | 3.352567 | 0.039216 | NA | 12 |
| 0.448980 | 1.448980 | 246 | 246 | 246 | 17 | 3.217458 | 0.069106 | NA | 35 |
| 1.448980 | 2.448980 | 332 | 332 | 332 | 18 | 3.279852 | 0.054217 | NA | 50 |
| 2.448980 | 3.448980 | 364 | 364 | 364 | 25 | 3.113558 | 0.068681 | NA | 46 |
| 3.448980 | 4.448980 | 427 | 427 | 427 | 23 | 3.105016 | 0.053864 | NA | 58 |
| 4.448980 | 5.448980 | 437 | 437 | 437 | 24 | 3.264375 | 0.054920 | NA | 58 |
| 5.448980 | 6.448980 | 431 | 431 | 431 | 28 | 3.105242 | 0.064965 | NA | 58 |
| 6.448980 | 7.448980 | 431 | 431 | 431 | 9 | 3.307304 | 0.020882 | NA | 64 |
| 7.448980 | 8.448980 | 434 | 434 | 434 | 31 | 3.108709 | 0.071429 | NA | 70 |
| 8.448980 | 9.448980 | 387 | 387 | 387 | 24 | 3.177814 | 0.062016 | NA | 48 |
| 9.448980 | 10.448980 | 309 | 309 | 309 | 21 | 2.941168 | 0.067961 | NA | 49 |
| 10.448980 | 11.448980 | 291 | 291 | 291 | 20 | 2.983642 | 0.068729 | NA | 43 |
| 11.448980 | 12.448980 | 244 | 244 | 244 | 18 | 2.681432 | 0.073770 | NA | 53 |
| 12.448980 | 13.448980 | 211 | 211 | 211 | 12 | 2.754740 | 0.056872 | NA | 37 |
| 13.448980 | 14.448980 | 193 | 193 | 193 | 12 | 2.805173 | 0.062176 | NA | 44 |
| 14.448980 | 15.448980 | 174 | 174 | 174 | 11 | 2.577714 | 0.063218 | NA | 47 |
| 15.448980 | 16.448980 | 200 | 200 | 200 | 21 | 2.493677 | 0.105000 | NA | 42 |
| 16.448980 | 17.448980 | 200 | 200 | 200 | 21 | 2.478333 | 0.105000 | NA | 41 |
| 17.448980 | 18.448980 | 200 | 200 | 200 | 20 | 2.247045 | 0.100000 | NA | 52 |
| 18.448980 | 19.448980 | 217 | 217 | 217 | 25 | 2.418665 | 0.115207 | NA | 55 |
| 19.448980 | 20.448980 | 213 | 213 | 213 | 25 | 2.293401 | 0.117371 | NA | 48 |
| 20.448980 | 21.448980 | 238 | 238 | 238 | 42 | 2.252850 | 0.176471 | NA | 58 |
| 21.448980 | 22.448980 | 215 | 215 | 215 | 33 | 2.083121 | 0.153488 | NA | 63 |
| 22.448980 | 23.448980 | 217 | 217 | 217 | 65 | 1.837798 | 0.299539 | NA | 47 |
| 23.448980 | 24.448980 | 199 | 199 | 199 | 50 | 1.672303 | 0.251256 | NA | 57 |
| 24.448980 | 25.448980 | 177 | 177 | 177 | 55 | 1.399781 | 0.310734 | NA | 41 |
| 25.448980 | 26.448980 | 189 | 189 | 189 | 82 | 1.256296 | 0.433862 | NA | 38 |
| 26.448980 | 27.448980 | 184 | 184 | 184 | 84 | 0.988427 | 0.456522 | NA | 45 |
| 27.448980 | 28.448980 | 137 | 137 | 137 | 71 | 0.894978 | 0.518248 | NA | 30 |
| 28.448980 | 29.448980 | 135 | 135 | 135 | 82 | 0.797639 | 0.607407 | NA | 14 |
| 29.448980 | 30.448980 | 72 | 72 | 72 | 40 | 0.641399 | 0.555556 | NA | 17 |
| 30.448980 | 31.448980 | 45 | 45 | 45 | 27 | 0.911684 | 0.600000 | NA | 10 |
| 31.448980 | 32.448980 | 23 | 23 | 23 | 16 | 0.711725 | 0.695652 | NA | 1 |
| 32.448980 | 33.448980 | 6 | 6 | 6 | 5 | -0.407843 | 0.833333 | NA | 1 |
| 33.448980 | 34.448980 | 3 | 3 | 3 | 2 | 0.326804 | 0.666667 | NA | 1 |

### K562

| bin_left | bin_right | n_elements | n_measured | n_testable | n_diagnostic_calls | median_activity | diagnostic_fraction | published_repressing_fraction | n_incomplete_contexts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| -4.551020 | -3.551020 | 1 | 1 | 1 | 0 | 5.827333 | 0.000000 | NA | 0 |
| -3.551020 | -2.551020 | 3 | 3 | 3 | 0 | 2.863734 | 0.000000 | NA | 1 |
| -2.551020 | -1.551020 | 10 | 10 | 10 | 1 | 5.120929 | 0.100000 | NA | 1 |
| -1.551020 | -0.551020 | 46 | 46 | 46 | 1 | 4.207178 | 0.021739 | NA | 4 |
| -0.551020 | 0.448980 | 102 | 102 | 102 | 2 | 4.504871 | 0.019608 | NA | 12 |
| 0.448980 | 1.448980 | 246 | 246 | 246 | 2 | 3.860753 | 0.008130 | NA | 35 |
| 1.448980 | 2.448980 | 332 | 332 | 332 | 1 | 3.967057 | 0.003012 | NA | 50 |
| 2.448980 | 3.448980 | 364 | 364 | 364 | 3 | 3.886518 | 0.008242 | NA | 46 |
| 3.448980 | 4.448980 | 427 | 427 | 427 | 2 | 3.780449 | 0.004684 | NA | 58 |
| 4.448980 | 5.448980 | 437 | 437 | 437 | 7 | 3.944639 | 0.016018 | NA | 58 |
| 5.448980 | 6.448980 | 431 | 431 | 431 | 7 | 3.789487 | 0.016241 | NA | 58 |
| 6.448980 | 7.448980 | 431 | 431 | 431 | 5 | 4.106109 | 0.011601 | NA | 64 |
| 7.448980 | 8.448980 | 434 | 434 | 434 | 8 | 3.756898 | 0.018433 | NA | 70 |
| 8.448980 | 9.448980 | 387 | 387 | 387 | 4 | 3.796657 | 0.010336 | NA | 48 |
| 9.448980 | 10.448980 | 309 | 309 | 309 | 3 | 3.486858 | 0.009709 | NA | 49 |
| 10.448980 | 11.448980 | 291 | 291 | 291 | 2 | 3.694707 | 0.006873 | NA | 43 |
| 11.448980 | 12.448980 | 244 | 244 | 244 | 2 | 3.313142 | 0.008197 | NA | 53 |
| 12.448980 | 13.448980 | 211 | 211 | 211 | 4 | 3.430164 | 0.018957 | NA | 37 |
| 13.448980 | 14.448980 | 193 | 193 | 193 | 1 | 3.562635 | 0.005181 | NA | 44 |
| 14.448980 | 15.448980 | 174 | 174 | 174 | 0 | 3.124913 | 0.000000 | NA | 47 |
| 15.448980 | 16.448980 | 200 | 200 | 200 | 4 | 3.073649 | 0.020000 | NA | 42 |
| 16.448980 | 17.448980 | 200 | 200 | 200 | 1 | 2.914865 | 0.005000 | NA | 41 |
| 17.448980 | 18.448980 | 200 | 200 | 200 | 3 | 2.811634 | 0.015000 | NA | 52 |
| 18.448980 | 19.448980 | 217 | 217 | 217 | 4 | 2.992709 | 0.018433 | NA | 55 |
| 19.448980 | 20.448980 | 213 | 213 | 213 | 3 | 2.644296 | 0.014085 | NA | 48 |
| 20.448980 | 21.448980 | 238 | 238 | 238 | 3 | 2.685480 | 0.012605 | NA | 58 |
| 21.448980 | 22.448980 | 215 | 215 | 215 | 7 | 2.747013 | 0.032558 | NA | 63 |
| 22.448980 | 23.448980 | 217 | 217 | 217 | 10 | 2.152933 | 0.046083 | NA | 47 |
| 23.448980 | 24.448980 | 199 | 199 | 199 | 10 | 1.947086 | 0.050251 | NA | 57 |
| 24.448980 | 25.448980 | 177 | 177 | 177 | 11 | 1.789259 | 0.062147 | NA | 41 |
| 25.448980 | 26.448980 | 189 | 189 | 189 | 12 | 1.591835 | 0.063492 | NA | 38 |
| 26.448980 | 27.448980 | 184 | 184 | 184 | 18 | 1.435670 | 0.097826 | NA | 45 |
| 27.448980 | 28.448980 | 137 | 137 | 137 | 18 | 1.036106 | 0.131387 | NA | 30 |
| 28.448980 | 29.448980 | 135 | 135 | 135 | 26 | 1.099696 | 0.192593 | NA | 14 |
| 29.448980 | 30.448980 | 72 | 72 | 72 | 10 | 0.952092 | 0.138889 | NA | 17 |
| 30.448980 | 31.448980 | 45 | 45 | 45 | 10 | 1.057801 | 0.222222 | NA | 10 |
| 31.448980 | 32.448980 | 23 | 23 | 23 | 2 | 1.269880 | 0.086957 | NA | 1 |
| 32.448980 | 33.448980 | 6 | 6 | 6 | 1 | 0.385850 | 0.166667 | NA | 1 |
| 33.448980 | 34.448980 | 3 | 3 | 3 | 1 | 0.047348 | 0.333333 | NA | 1 |

### SK-N-SH

| bin_left | bin_right | n_elements | n_measured | n_testable | n_diagnostic_calls | median_activity | diagnostic_fraction | published_repressing_fraction | n_incomplete_contexts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| -4.551020 | -3.551020 | 1 | 1 | 1 | 0 | 6.127373 | 0.000000 | NA | 0 |
| -3.551020 | -2.551020 | 3 | 3 | 3 | 0 | 4.518733 | 0.000000 | NA | 1 |
| -2.551020 | -1.551020 | 10 | 10 | 10 | 2 | 4.637710 | 0.200000 | NA | 1 |
| -1.551020 | -0.551020 | 46 | 46 | 46 | 2 | 3.906752 | 0.043478 | NA | 4 |
| -0.551020 | 0.448980 | 102 | 102 | 102 | 5 | 4.025473 | 0.049020 | NA | 12 |
| 0.448980 | 1.448980 | 246 | 246 | 246 | 9 | 3.539947 | 0.036585 | NA | 35 |
| 1.448980 | 2.448980 | 332 | 332 | 332 | 19 | 3.667156 | 0.057229 | NA | 50 |
| 2.448980 | 3.448980 | 364 | 364 | 364 | 19 | 3.562993 | 0.052198 | NA | 46 |
| 3.448980 | 4.448980 | 427 | 427 | 427 | 23 | 3.529915 | 0.053864 | NA | 58 |
| 4.448980 | 5.448980 | 437 | 437 | 437 | 22 | 3.552799 | 0.050343 | NA | 58 |
| 5.448980 | 6.448980 | 431 | 431 | 431 | 26 | 3.432623 | 0.060325 | NA | 58 |
| 6.448980 | 7.448980 | 431 | 431 | 431 | 15 | 3.694902 | 0.034803 | NA | 64 |
| 7.448980 | 8.448980 | 434 | 434 | 434 | 25 | 3.431627 | 0.057604 | NA | 70 |
| 8.448980 | 9.448980 | 387 | 387 | 387 | 14 | 3.477851 | 0.036176 | NA | 48 |
| 9.448980 | 10.448980 | 309 | 309 | 309 | 18 | 3.295487 | 0.058252 | NA | 49 |
| 10.448980 | 11.448980 | 291 | 291 | 291 | 11 | 3.320180 | 0.037801 | NA | 43 |
| 11.448980 | 12.448980 | 244 | 244 | 244 | 20 | 2.941503 | 0.081967 | NA | 53 |
| 12.448980 | 13.448980 | 211 | 211 | 211 | 14 | 3.104202 | 0.066351 | NA | 37 |
| 13.448980 | 14.448980 | 193 | 193 | 193 | 20 | 3.094169 | 0.103627 | NA | 44 |
| 14.448980 | 15.448980 | 174 | 174 | 174 | 13 | 2.701476 | 0.074713 | NA | 47 |
| 15.448980 | 16.448980 | 200 | 200 | 200 | 24 | 2.840680 | 0.120000 | NA | 42 |
| 16.448980 | 17.448980 | 200 | 200 | 200 | 15 | 2.748245 | 0.075000 | NA | 41 |
| 17.448980 | 18.448980 | 200 | 200 | 200 | 28 | 2.448186 | 0.140000 | NA | 52 |
| 18.448980 | 19.448980 | 217 | 217 | 217 | 33 | 2.634687 | 0.152074 | NA | 55 |
| 19.448980 | 20.448980 | 213 | 213 | 213 | 38 | 2.321662 | 0.178404 | NA | 48 |
| 20.448980 | 21.448980 | 238 | 238 | 238 | 43 | 2.383444 | 0.180672 | NA | 58 |
| 21.448980 | 22.448980 | 215 | 215 | 215 | 40 | 2.158647 | 0.186047 | NA | 63 |
| 22.448980 | 23.448980 | 217 | 217 | 217 | 62 | 1.830523 | 0.285714 | NA | 47 |
| 23.448980 | 24.448980 | 199 | 199 | 199 | 55 | 1.702979 | 0.276382 | NA | 57 |
| 24.448980 | 25.448980 | 177 | 177 | 177 | 58 | 1.563505 | 0.327684 | NA | 41 |
| 25.448980 | 26.448980 | 189 | 189 | 189 | 70 | 1.462622 | 0.370370 | NA | 38 |
| 26.448980 | 27.448980 | 184 | 184 | 184 | 71 | 1.233697 | 0.385870 | NA | 45 |
| 27.448980 | 28.448980 | 137 | 137 | 137 | 62 | 1.206740 | 0.452555 | NA | 30 |
| 28.448980 | 29.448980 | 135 | 135 | 135 | 70 | 1.160864 | 0.518519 | NA | 14 |
| 29.448980 | 30.448980 | 72 | 72 | 72 | 31 | 0.967145 | 0.430556 | NA | 17 |
| 30.448980 | 31.448980 | 45 | 45 | 45 | 19 | 1.457513 | 0.422222 | NA | 10 |
| 31.448980 | 32.448980 | 23 | 23 | 23 | 12 | 0.802687 | 0.521739 | NA | 1 |
| 32.448980 | 33.448980 | 6 | 6 | 6 | 3 | 0.136176 | 0.500000 | NA | 1 |
| 33.448980 | 34.448980 | 3 | 3 | 3 | 1 | 0.764646 | 0.333333 | NA | 1 |

## Figure and reproduction

![Activity/FDR diagnostic by score](../figures/scoring_validation.png)

PNG (300 dpi), PDF and SVG are saved in results/figures/. The figure deliberately labels the available endpoint and the failed gate rather than claiming published repressor fractions.

Run `PATH=/opt/miniconda3/envs/re1-gates/bin:$PATH MPLCONFIGDIR=/tmp/re1-matplotlib python -m scripts.validate_scoring_activity` from the repository root with the cached inputs. Exit code 2 is intentional: the diagnostic artifacts are published, but gate_metrics_allowed remains false in data/processed/scoring_validation/gate.json. No gate metrics, models or candidate ranking are run. Input/output SHA-256 hashes are in manifest.json.

**Required resolution:** obtain or reconstruct and independently validate the exact Figure 2B repression null, multiplicity scope and per-element calls, including enhancer handling. Then rerun this threshold analysis with those labels. Do not reverse signs or change 20.86 to resolve a label mismatch.

## Sources

- [Mouri et al., Figure 2 and STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903721/).

- [Published Table S6](https://ars.els-cdn.com/content/image/1-s2.0-S2666979X22001926-mmc7.zip).

- [Author processed data](https://github.com/tewhey-lab/duoREST/tree/main/processed_data).

- [Author motif-score selection](https://github.com/tewhey-lab/duoREST/blob/main/README.md).

- [DUOmodel.R, normalization and contrasts](https://github.com/tewhey-lab/MPRAduo/blob/master/DUOmodel.R).

- [Author figure-generation notebook](https://github.com/tewhey-lab/duoREST/blob/main/figure_generation/duoREST_fig_generation_R.ipynb).
