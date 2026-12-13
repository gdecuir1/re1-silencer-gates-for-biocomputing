# Continuous mammalian conservation

**Corrected sanity gate: PASS.** Reused the existing windows for 12,815 verified hg38 elements. No conservation was re-extracted; feature values, coverage and the m-value are unchanged.

**Headline descriptive result: after controlling for FIMO, conservation–repression correlations are near zero in all 5 contexts (partial Spearman -0.052010 to 0.039559).** These data show little residual monotonic association in this preview; incremental predictive value remains a question for held-out modeling.

**Gate-outcome preview (existing above-threshold candidates):** FIMO-adjusted phyloP correlations are 0.206101–0.261497 for scrambled-pair dynamic range and 0.252124 for cross-context minimum percentile. These endpoints differ from NegCtrl-relative repression; the all-score scrambled comparison is reported separately.

## Why the gate was revised

This is an explicitly user-authorized correction to check design after observing the original failure, not a correction to the conservation data or an independently preregistered test. The original failing gate is retained below and in the [archived report](../archive/conservation_original_gate/conservation.md).

**Primary motif feature: phyloP.** phyloP evaluates individual alignment columns. **Secondary feature: full-element phastCons.** phastCons uses a hidden Markov model and neighboring columns to infer conserved elements, so a motif and its flanks can share the same conserved block. Its 21-base-versus-flank contrast is therefore removed from the gate; phastCons remains a secondary 200-base feature. This is a scale distinction, not a fixed claim that every phastCons block is hundreds of bases long. [UCSC method description](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons470way).

**Population check:** compare above-threshold canonical sites (FIMO ≥20.86) with noMotif using mean phyloP in fully covered motif windows. The directional median criterion remains >0; only the canonical comparison population changes. Below-threshold sites remain visible as a third stratum. The existing within-element phyloP criterion remains median difference >0 and fraction positive >0.5 across all fully covered canonical elements.

The measured source inventory has **6,582/8,436 (78.02%)** canonical elements below 20.86. This is the full-library fraction, not the roughly 74% chr8-pilot fraction. Transposon enrichment is a proposed biological explanation, not something measured by this analysis; low score alone does not establish evolutionary age or absence of function.

## Corrected checks

| check | track | expected | observed_median_difference | observed_fraction_positive | passed |
| --- | --- | --- | --- | --- | --- |
| canonical motif versus own flanks | phyloP | median difference > 0 and fraction positive > 0.5 | 0.111719 | 0.571073 | True |
| above-threshold canonical versus noMotif | phyloP | above-threshold median minus noMotif median > 0 | 0.750238 | NA | True |

### Score-stratified motif-window phyloP distributions

Each source element is counted once, irrespective of its measured cell/enhancer contexts. Primary comparisons require all 21 bases. Exclusions for absent verified coordinates, partial windows and no-data windows are explicit. All source canonical FIMO scores must be finite; missing scores trigger an error rather than assignment below the threshold.

| stratum | n | mean | median | p05 | p25 | p75 | p95 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| canonical_above_m_value | 1835 | 1.663438 | 0.881952 | -0.850129 | -0.055286 | 2.975286 | 6.199405 |
| canonical_below_m_value | 6464 | 0.486337 | -0.061500 | -1.433383 | -0.570155 | 0.868202 | 4.943305 |
| noMotif | 4359 | 0.647903 | 0.131714 | -1.169552 | -0.377714 | 1.130095 | 4.622291 |

| stratum | source_elements | missing_coordinates | partial | no_data | n |
| --- | --- | --- | --- | --- | --- |
| canonical_above_m_value | 1854 | 9 | 8 | 2 | 1835 |
| canonical_below_m_value | 6582 | 27 | 86 | 5 | 6464 |
| noMotif | 4430 | 15 | 52 | 4 | 4359 |

[Full per-element stratum values, including exclusions](conservation_stratum_values.csv) · [Complete and any-observed distribution summaries](conservation_strata.csv). The per-element CSV contains every observed value, so these are not just selected quantiles.

![PhyloP distributions by FIMO stratum](../figures/conservation_strata.png)

[PDF](../figures/conservation_strata.pdf) · [SVG](../figures/conservation_strata.svg). The histogram uses shared 0.25-score-unit bins and includes pooled canonical elements; the empirical CDF includes every complete observation. Neither fits a mixture or smooths the data to manufacture modes. At this displayed resolution, the pooled canonical histogram has a dominant peak near zero and a long right tail, without two clearly separated peaks. Strong sites have a broader conserved tail. These are descriptive observations, not a formal multimodality test; bimodality is not established here.

### Any-observed coverage sensitivity (not used to change the gate)

| stratum | scope | source_elements | missing_coordinates | partial | no_data | n | mean | sd | min | p01 | p05 | p25 | median | p75 | p95 | p99 | max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| canonical_above_m_value | any_observed | 1854 | 9 | 8 | 2 | 1843 | 1.659283 | 2.274136 | -3.845667 | -1.580995 | -0.853243 | -0.057048 | 0.881667 | 2.968643 | 6.197529 | 7.715566 | 10.072238 |
| canonical_below_m_value | any_observed | 6582 | 27 | 86 | 5 | 6550 | 0.478906 | 1.945554 | -14.655333 | -2.865459 | -1.438955 | -0.575583 | -0.064571 | 0.861298 | 4.935471 | 6.891270 | 9.178619 |
| noMotif | any_observed | 4430 | 15 | 52 | 4 | 4411 | 0.640690 | 1.824288 | -13.516857 | -2.115338 | -1.171952 | -0.378738 | 0.127143 | 1.113524 | 4.604595 | 6.953162 | 9.541000 |

## Original failing gate: preserved

| check | track | expected | observed_median_difference | observed_fraction_positive | passed |
| --- | --- | --- | --- | --- | --- |
| canonical motif versus own flanks | phyloP | median difference > 0 and fraction positive > 0.5 | 0.111719 | 0.571073 | True |
| canonical motif versus noMotif window | phyloP | canonical median minus noMotif median > 0 | -0.065667 | NA | False |
| canonical motif versus own flanks | phastCons | median difference > 0 and fraction positive > 0.5 | -0.001309 | 0.455105 | False |
| canonical motif versus noMotif window | phastCons | canonical median minus noMotif median > 0 | -0.010524 | NA | False |

The original checks required both tracks to pass the paired comparison and the whole-canonical population median comparison. Their failure is unchanged. The phastCons motif-scale requirement and the pooled canonical median requirement are superseded by the authorized criteria above; they are not erased or relabelled as passes.

### Original pooled motif-window distributions

| track | population | scope | n | mean | sd | p05 | p25 | median | p75 | p95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| phyloP | motif | complete | 8299 | 0.746607 | 2.082743 | -1.324271 | -0.482690 | 0.066048 | 1.369381 | 5.507252 |
| phyloP | motif | any_observed | 8393 | 0.738103 | 2.080350 | -1.339924 | -0.487810 | 0.059238 | 1.355857 | 5.491229 |
| phyloP | noMotif | complete | 4359 | 0.647903 | 1.830169 | -1.169552 | -0.377714 | 0.131714 | 1.130095 | 4.622291 |
| phyloP | noMotif | any_observed | 4411 | 0.640690 | 1.824288 | -1.171952 | -0.378738 | 0.127143 | 1.113524 | 4.604595 |
| phastCons | motif | complete | 8299 | 0.260267 | 0.336651 | 0.000000 | 0.001143 | 0.049429 | 0.516905 | 0.945100 |
| phastCons | motif | any_observed | 8393 | 0.258798 | 0.336343 | 0.000000 | 0.001095 | 0.047952 | 0.513286 | 0.944686 |
| phastCons | noMotif | complete | 4359 | 0.236956 | 0.310314 | 0.000048 | 0.001524 | 0.059952 | 0.419500 | 0.919462 |
| phastCons | noMotif | any_observed | 4411 | 0.235345 | 0.309690 | 0.000048 | 0.001524 | 0.058905 | 0.414762 | 0.917238 |

### Within-element comparisons

| track | population | n | excluded_partial_or_missing | mean_difference | median_difference | p05_difference | p95_difference | fraction_motif_greater | n_equal |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| phyloP | motif | 7640 | 760 | 0.458588 | 0.111719 | -1.278644 | 3.719272 | 0.571073 | 0 |
| phyloP | noMotif | 4034 | 381 | 0.169344 | 0.037714 | -1.242620 | 2.217835 | 0.531978 | 0 |
| phastCons | motif | 7640 | 760 | 0.088721 | -0.001309 | -0.207779 | 0.689069 | 0.455105 | 2 |
| phastCons | noMotif | 4034 | 381 | 0.038254 | -0.003646 | -0.238166 | 0.429568 | 0.426624 | 1 |

The canonical phyloP paired comparison is unchanged and remains part of the corrected gate. The phastCons and noMotif paired rows are retained as descriptive diagnostics.

## Secondary full-element phastCons

| population | n | mean | median | p05 | p95 |
| --- | --- | --- | --- | --- | --- |
| motif | 7640 | 0.183871 | 0.082842 | 0.001360 | 0.728874 |
| noMotif | 4034 | 0.205903 | 0.102990 | 0.002165 | 0.753082 |

These distributions describe fully covered 200-base elements and do not gate the motif analysis. All extracted phastCons windows remain in the feature CSV for audit; the joined modeling dataset includes phastCons **full-element** columns only.

## Coverage and windows

| track | window | population | n_elements | any_values | complete | partial | no_data | chromosome_absent |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| phyloP | motif | all | 12815 | 12804 | 12658 | 146 | 11 | 0 |
| phyloP | motif | motif | 8400 | 8393 | 8299 | 94 | 7 | 0 |
| phyloP | motif | noMotif | 4415 | 4411 | 4359 | 52 | 4 | 0 |
| phyloP | element | all | 12815 | 12814 | 11674 | 1140 | 1 | 0 |
| phyloP | element | motif | 8400 | 8400 | 7640 | 760 | 0 | 0 |
| phyloP | element | noMotif | 4415 | 4414 | 4034 | 380 | 1 | 0 |
| phyloP | flank | all | 12815 | 12814 | 11731 | 1083 | 1 | 0 |
| phyloP | flank | motif | 8400 | 8400 | 7676 | 724 | 0 | 0 |
| phyloP | flank | noMotif | 4415 | 4414 | 4055 | 359 | 1 | 0 |
| phastCons | motif | all | 12815 | 12804 | 12658 | 146 | 11 | 0 |
| phastCons | motif | motif | 8400 | 8393 | 8299 | 94 | 7 | 0 |
| phastCons | motif | noMotif | 4415 | 4411 | 4359 | 52 | 4 | 0 |
| phastCons | element | all | 12815 | 12814 | 11674 | 1140 | 1 | 0 |
| phastCons | element | motif | 8400 | 8400 | 7640 | 760 | 0 | 0 |
| phastCons | element | noMotif | 4415 | 4414 | 4034 | 380 | 1 | 0 |
| phastCons | flank | all | 12815 | 12814 | 11731 | 1083 | 1 | 0 |
| phastCons | flank | motif | 8400 | 8400 | 7676 | 724 | 0 | 0 |
| phastCons | flank | noMotif | 4415 | 4414 | 4055 | 359 | 1 | 0 |

Motif offsets (90, 110) are zero-based inclusive: 21 bases, with 179 complementary flank bases in each 200-base element. Reverse-strand windows are oriented before slicing. Means, maxima and positive fractions use observed bases, with explicit covered/requested counts and complete/partial/no-data status. No-data values stay missing; negative phyloP values are retained. The gate and preview use complete windows. [Unchanged feature CSV](../../data/processed/conservation_features.csv).

## Join assertion

**PASS: 267,440 source rows → 267,440 joined rows.** The many-to-one element-ID join preserves element × cell × enhancer keys, order, all original columns and missingness. No enhancers are aggregated or activities imputed.

Rows without verified coordinates: **11,140**; rows without a phyloP motif mean: **11,360**. Controls and unverified native coordinates remain present with missing features.

[Joined dataset](../../data/processed/analysis_dataset_conservation.csv).

## Descriptive preview — not modeling

All canonical elements, above and below 20.86, are eligible in each of the five fixed passing contexts. Repression is the same-cell/same-enhancer NegCtrl median minus activity; positive means greater repression. This is not scrambled dynamic range or cross-context robustness. Raw and adjusted correlations use the same complete cases: fully covered phyloP motif window, measured repression and FIMO. Missingness counts overlap.

Partial Spearman is Pearson correlation between residual ranks of phyloP and repression after separately regressing each on ranked FIMO with an intercept; ties use average ranks. This is residual rank association, not causal evidence or held-out predictive improvement.

| cell_type | enhancer | n_canonical | n_complete_cases | n_excluded | missing_coordinates | incomplete_or_missing_motif | missing_repression | missing_fimo | spearman_phyloP_repression | partial_spearman_given_fimo |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| HepG2 | En19 | 8436 | 7640 | 796 | 36 | 137 | 673 | 0 | 0.078810 | -0.016174 |
| K562 | En09 | 8436 | 7766 | 670 | 36 | 137 | 546 | 0 | 0.044979 | -0.032860 |
| K562 | En11 | 8436 | 6518 | 1918 | 36 | 137 | 1809 | 0 | 0.120071 | 0.039559 |
| K562 | En19 | 8436 | 7640 | 796 | 36 | 137 | 673 | 0 | 0.069513 | -0.014877 |
| SK-N-SH | En19 | 8436 | 7640 | 796 | 36 | 137 | 673 | 0 | 0.041591 | -0.052010 |

**HepG2/En19:** raw ρ = 0.078810; after FIMO, **ρ = -0.016174** — near zero (the existing descriptive |ρ| < 0.10 rule).

**K562/En09:** raw ρ = 0.044979; after FIMO, **ρ = -0.032860** — near zero (the existing descriptive |ρ| < 0.10 rule).

**K562/En11:** raw ρ = 0.120071; after FIMO, **ρ = 0.039559** — near zero (the existing descriptive |ρ| < 0.10 rule).

**K562/En19:** raw ρ = 0.069513; after FIMO, **ρ = -0.014877** — near zero (the existing descriptive |ρ| < 0.10 rule).

**SK-N-SH/En19:** raw ρ = 0.041591; after FIMO, **ρ = -0.052010** — near zero (the existing descriptive |ρ| < 0.10 rule).

## Conservation versus gate outcomes — descriptive preview

**Cross-context robustness: raw Spearman 0.356396; FIMO-adjusted Spearman 0.252124, n=1,098 — a positive residual rank association.**

Primary dynamic-range analysis follows the candidate rankings: canonical FIMO ≥20.86, scrambled references only, in the same five passing contexts. A separate all-score scrambled cohort matches the wider score scope of the existing repression preview. NegCtrl fallback is excluded from both. Dynamic range is scrambled ON minus intact OFF in log2 units; both states must be measured.

The same complete-case rule and partial-correlation implementation as the repression preview are used: fully covered 21-base phyloP window, measured outcome and finite FIMO. Raw and partial coefficients use identical rows. Partial Spearman is Pearson correlation of residual average-tie ranks after regressing each ranked variable on ranked FIMO plus an intercept. Missing measurements remain missing.

### Primary per-context dynamic range (above m-value)

| cell_type | enhancer | n_source | n_complete_cases | n_excluded | spearman_phyloP_outcome | partial_spearman_given_fimo |
| --- | --- | --- | --- | --- | --- | --- |
| HepG2 | En19 | 1292 | 1111 | 181 | 0.364211 | 0.261497 |
| K562 | En09 | 1292 | 1137 | 155 | 0.330498 | 0.206101 |
| K562 | En11 | 1292 | 817 | 475 | 0.346842 | 0.235979 |
| K562 | En19 | 1292 | 1111 | 181 | 0.350533 | 0.248013 |
| SK-N-SH | En19 | 1292 | 1111 | 181 | 0.347265 | 0.246751 |

### Cross-context minimum rank percentile (one row per element)

Use the existing above-threshold, scrambled-only candidates measured in at least four of five contexts. The saved minimum percentile is retained: ranks and their original context denominators are **not recomputed** after conservation exclusions. Missing contexts are not assigned a worst rank.

| cell_type | enhancer | n_source | n_complete_cases | n_excluded | spearman_phyloP_outcome | partial_spearman_given_fimo |
| --- | --- | --- | --- | --- | --- | --- |
| across_contexts | five_passing_contexts | 1108 | 1098 | 10 | 0.356396 | 0.252124 |

The original 1,108 candidates give FIMO-versus-robustness Spearman **0.578253**. In the 1,098 conservation-complete cases that coefficient is **0.577495**; this is the matched cohort for adjustment.

### Does conservation account for remaining variation?

For a descriptive linear regression on **ranks**, squared partial correlation is **6.3566%** of the rank variance remaining after FIMO. Adding ranked phyloP increases in-sample rank R² by **4.2367 percentage points**. These quantities concern ranks, not raw activity variance or held-out predictive gain. The original 0.58 Spearman coefficient does not establish that two thirds of biological activity variance is unexplained.

A residual association is observed; its predictive usefulness must be tested on held-out data.

### All-score scrambled dynamic-range comparison

| cell_type | enhancer | n_source | n_complete_cases | n_excluded | spearman_phyloP_outcome | partial_spearman_given_fimo |
| --- | --- | --- | --- | --- | --- | --- |
| HepG2 | En19 | 5866 | 5069 | 797 | 0.163490 | 0.079011 |
| K562 | En09 | 5866 | 5181 | 685 | 0.160176 | 0.088543 |
| K562 | En11 | 5866 | 4035 | 1831 | 0.144424 | 0.080623 |
| K562 | En19 | 5866 | 5069 | 797 | 0.157892 | 0.078542 |
| SK-N-SH | En19 | 5866 | 5069 | 797 | 0.163839 | 0.069586 |

### Coverage and exclusions

Source counts include designed scrambled references whose activity may be missing. Missingness reasons overlap; n_excluded is the union, not their sum. Incomplete motif coverage includes partial, no-data and unavailable coordinate windows.

| outcome | cohort | cell_type | enhancer | n_source | n_complete_cases | missing_conservation | incomplete_motif | missing_outcome | missing_fimo | missing_pair |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dynamic_range | above_m_value | HepG2 | En19 | 1292 | 1111 | 8 | 15 | 171 | 0 | 171 |
| dynamic_range | above_m_value | K562 | En09 | 1292 | 1137 | 8 | 15 | 145 | 0 | 145 |
| dynamic_range | above_m_value | K562 | En11 | 1292 | 817 | 8 | 15 | 467 | 0 | 467 |
| dynamic_range | above_m_value | K562 | En19 | 1292 | 1111 | 8 | 15 | 171 | 0 | 171 |
| dynamic_range | above_m_value | SK-N-SH | En19 | 1292 | 1111 | 8 | 15 | 171 | 0 | 171 |
| dynamic_range | all_canonical_scores | HepG2 | En19 | 5866 | 5069 | 30 | 96 | 713 | 0 | 713 |
| dynamic_range | all_canonical_scores | K562 | En09 | 5866 | 5181 | 30 | 96 | 600 | 0 | 600 |
| dynamic_range | all_canonical_scores | K562 | En11 | 5866 | 4035 | 30 | 96 | 1765 | 0 | 1765 |
| dynamic_range | all_canonical_scores | K562 | En19 | 5866 | 5069 | 30 | 96 | 713 | 0 | 713 |
| dynamic_range | all_canonical_scores | SK-N-SH | En19 | 5866 | 5069 | 30 | 96 | 713 | 0 | 713 |
| minimum_rank_percentile | above_m_value_coverage_4_of_5 | across_contexts | five_passing_contexts | 1108 | 1098 | 7 | 10 | 0 | 0 | 0 |

[Full coefficients and rank-variance calculations](conservation_gate_preview.csv) · [Per-element inclusion/exclusion audit](conservation_gate_preview_cases.csv).

## Track provenance and reproducibility

[Hiller Lab 470 Mammals](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cons470way): **470 assemblies from 431 distinct species**, as documented by UCSC. The earlier metadata incorrectly called 470 a species count. Correcting this label does not change the files or their values. Both tracks and their exact URLs remain fixed.

| track | etag | last_modified | range_status | resolved_url | total_bytes | url |
| --- | --- | --- | --- | --- | --- | --- |
| phastCons | "12da606c9-60688f3736ac8" | Sat, 30 Sep 2023 00:52:10 GMT | 206 | http://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons470way/hg38.phastCons470way.bw | 5060822729 | http://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons470way/hg38.phastCons470way.bw |
| phyloP | "2ae27e257-60467d8668883" | Sat, 02 Sep 2023 22:31:59 GMT | 206 | http://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP470way/hg38.phyloP470way.bw | 11511784023 | http://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP470way/hg38.phyloP470way.bw |

The original extraction used verified HTTP byte ranges after HTTPS timeouts, never a genome-wide bigWig download. This revision is completely offline: array/receipt hashes, coordinate hashes and the original extraction manifest are checked locally. Remote identities shown above are the recorded extraction identities, not freshly queried headers. Missing or changed caches fail; there is no automatic remote fallback.

Run `make conservation PYTHON=.venv/bin/python`. [Original extraction manifest](../archive/conservation_original_gate/conservation_manifest.json) · [Two-run receipt](conservation_reproducibility.json). The manifest records the user-authorized revision, original failed verdict, fixed m-value and unchanged feature hash. No data are staged or committed.
