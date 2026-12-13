# Continuous MPRA analysis dataset

**Built 267,440 rows at element × cell_type × enhancer resolution. No enhancer aggregation and no binary silencer calls.**

## Authorized override and retained limitation

gate_metrics_allowed = true. The Figure 2B binary silencer labels could not be reproduced, but this project does not consume those labels. Continuous activities are exact against GEO including missingness, and all 7,005 available published canonical scores match. Repression is the same-cell, same-enhancer NegCtrl median minus activity; enhancers remain separate. The binary-label finding remains an explicit limitation.

The original validation status remains recorded as FAIL; scoring and sign checks passed. The unresolved Figure 2B binary classification is not consumed here. Supplied padj is retained unchanged, not filtered or interpreted as a matched-enhancer repression FDR. This dataset authorizes continuous analysis; it does not demonstrate a working NOT gate. See [the scoring audit](scoring_validation.md).

## Source accounting and assertions

Only the explicitly requested motif, noMotif and NegCtrl populations are included. Other WGREST populations (variants, scrambled sequences and other controls) are counted as outside this dataset's scope, not silently removed. Source missing measurements stay as rows. No missing context is synthesized; every existing source key appears exactly once.

| cell_type | source_rows_all_populations | selected_source_rows | excluded_other_populations | dataset_rows |
| --- | --- | --- | --- | --- |
| GM12878 | 139325 | 66860 | 72465 | 66860 |
| HepG2 | 139325 | 66860 | 72465 | 66860 |
| K562 | 139325 | 66860 | 72465 | 66860 |
| SK-N-SH | 139325 | 66860 | 72465 | 66860 |

| population | elements | rows | measured_activity | missing_activity | missing_padj | missing_hg38 | missing_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| NegCtrl | 506 | 10120 | 7596 | 2524 | 2528 | 10120 | 10120 |
| motif | 8436 | 168720 | 149024 | 19696 | 19848 | 720 | 0 |
| noMotif | 4430 | 88600 | 78008 | 10592 | 10660 | 300 | 88600 |

Expected from selected source: **267,440** rows; observed **267,440**. Duplicate keys: **0**. `assert_source_rows` checks both the row count and exact sorted key sets; metadata joins are many-to-one and fail on duplicated metadata. All GEO activities, including missingness, are required to match the authors' tables before their padj column is joined.

## Repression sign and example

**repression = median(NegCtrl activity in the SAME cell and enhancer) − raw activity. Positive means greater repression relative to that context; negative means activity above its baseline.** Units are log2 activity difference. Missing activity or baseline gives missing repression, never zero. Baseline medians use measured NegCtrl elements only; SD uses ddof=1 and quantiles use linear interpolation. NegCtrl rows use the same full context baseline (not leave-one-out).

Observed example: `REST_chr10:100059172-100059372_Ref`, HepG2/En11: baseline **0.649343** − raw activity **0.344774** = repression **0.304570**. The raw activity is positive, yet the element represses relative to its matched baseline.

## Ranked contexts

Ranking uses Spearman ρ between canonical-core FIMO score and continuous repression, separately in each cell/enhancer; Pearson r is a sensitivity check. Only paired finite measurements enter correlations; n is shown. Missingness, padj, and the 20.86 split do not filter these pairs. Expected contexts: 4 cells × 5 enhancers = 20; observed: **20**. The motif-versus-noMotif gap is median(noMotif raw activity) minus median(motif raw activity), equivalently motif minus noMotif median repression in that context. Positive gap means motif elements repress more. Correlations are unitless; baseline, spread and gaps are in log2 activity units.

| rank | cell_type | enhancer | negctrl_n_measured | negctrl_baseline | negctrl_sd | negctrl_iqr | motif_n_measured | motif_vs_noMotif_gap | n_correlation_pairs | spearman_rho | pearson_r | recommendation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | SK-N-SH | En02 | 391 | 0.019782 | 0.572775 | 0.667763 | 7602 | 0.736512 | 7602 | 0.569524 | 0.534339 | primary_within_cell |
| 2 | SK-N-SH | En11 | 241 | 0.722148 | 0.631622 | 0.764692 | 6627 | 0.528778 | 6627 | 0.535044 | 0.526315 | secondary_positive_context |
| 3 | HepG2 | En02 | 391 | 0.104707 | 0.859473 | 0.952982 | 7602 | 0.864154 | 7602 | 0.531153 | 0.525783 | primary_within_cell |
| 4 | HepG2 | En11 | 241 | 0.649343 | 0.713771 | 0.892851 | 6627 | 0.760340 | 6627 | 0.508362 | 0.522477 | secondary_positive_context |
| 5 | K562 | En02 | 391 | -0.021521 | 0.709683 | 0.655715 | 7602 | 0.558244 | 7602 | 0.505821 | 0.452307 | primary_within_cell |
| 6 | HepG2 | En19 | 441 | 2.371066 | 0.672487 | 0.894126 | 7763 | 0.437221 | 7763 | 0.505190 | 0.510725 | secondary_positive_context |
| 7 | K562 | En11 | 241 | 1.189258 | 0.867151 | 0.960674 | 6627 | 0.426333 | 6627 | 0.502676 | 0.498508 | secondary_positive_context |
| 8 | GM12878 | En09 | 468 | 1.892026 | 0.612074 | 0.817361 | 7890 | 0.178721 | 7890 | 0.480660 | 0.485034 | primary_within_cell |
| 9 | SK-N-SH | En19 | 441 | 2.715021 | 0.838891 | 1.212715 | 7763 | 0.484946 | 7763 | 0.471737 | 0.481736 | secondary_positive_context |
| 10 | K562 | En19 | 441 | 2.654989 | 1.126803 | 1.530632 | 7763 | 0.247621 | 7763 | 0.450687 | 0.465141 | secondary_positive_context |
| 11 | HepG2 | En09 | 468 | 2.800232 | 0.747276 | 1.088735 | 7890 | 0.103488 | 7890 | 0.447602 | 0.454765 | secondary_positive_context |
| 12 | SK-N-SH | En09 | 468 | 3.403238 | 0.970192 | 1.448228 | 7890 | 0.084602 | 7890 | 0.431452 | 0.444546 | secondary_positive_context |
| 13 | K562 | En09 | 468 | 4.324276 | 1.191764 | 1.601422 | 7890 | 0.039356 | 7890 | 0.407158 | 0.438163 | secondary_positive_context |
| 14 | GM12878 | En19 | 441 | 2.598984 | 0.652040 | 0.879286 | 7763 | 0.302043 | 7763 | 0.396786 | 0.420664 | secondary_positive_context |
| 15 | HepG2 | En21 | 358 | 4.447825 | 0.650851 | 0.880535 | 7374 | 0.070584 | 7374 | 0.373306 | 0.383383 | secondary_positive_context |
| 16 | GM12878 | En21 | 358 | 2.918890 | 0.704589 | 0.822783 | 7374 | 0.117653 | 7374 | 0.349552 | 0.363847 | secondary_positive_context |
| 17 | SK-N-SH | En21 | 358 | 5.349708 | 0.884104 | 1.342348 | 7374 | -0.013649 | 7374 | 0.337805 | 0.353646 | secondary_positive_context |
| 18 | K562 | En21 | 358 | 5.236414 | 1.124585 | 1.658410 | 7374 | -0.046177 | 7374 | 0.337556 | 0.351710 | secondary_positive_context |
| 19 | GM12878 | En11 | 241 | 0.474021 | 0.859428 | 0.943900 | 6627 | 0.225496 | 6627 | 0.276431 | 0.289094 | secondary_positive_context |
| 20 | GM12878 | En02 | 391 | 0.014298 | 0.883112 | 0.870999 | 7602 | 0.281151 | 7602 | 0.275889 | 0.274573 | secondary_positive_context |

### Additional baseline spread (same ranking)

| rank | cell_type | enhancer | negctrl_n_source | negctrl_n_measured | negctrl_q25 | negctrl_q75 | negctrl_p05 | negctrl_p95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | SK-N-SH | En02 | 506 | 391 | -0.340624 | 0.327139 | -0.932107 | 0.846559 |
| 2 | SK-N-SH | En11 | 506 | 241 | 0.344548 | 1.109241 | -0.181978 | 1.727363 |
| 3 | HepG2 | En02 | 506 | 391 | -0.406116 | 0.546866 | -1.284595 | 1.049299 |
| 4 | HepG2 | En11 | 506 | 241 | 0.183204 | 1.076055 | -0.603158 | 1.724927 |
| 5 | K562 | En02 | 506 | 391 | -0.356960 | 0.298755 | -0.997279 | 1.002085 |
| 6 | HepG2 | En19 | 506 | 441 | 1.902819 | 2.796945 | 1.276762 | 3.395232 |
| 7 | K562 | En11 | 506 | 241 | 0.746062 | 1.706736 | 0.028538 | 2.737112 |
| 8 | GM12878 | En09 | 506 | 468 | 1.444209 | 2.261569 | 0.694746 | 2.768663 |
| 9 | SK-N-SH | En19 | 506 | 441 | 2.108061 | 3.320775 | 1.336783 | 3.995661 |
| 10 | K562 | En19 | 506 | 441 | 1.912793 | 3.443425 | 0.861345 | 4.347981 |
| 11 | HepG2 | En09 | 506 | 468 | 2.248124 | 3.336859 | 1.449290 | 3.837397 |
| 12 | SK-N-SH | En09 | 506 | 468 | 2.653761 | 4.101989 | 1.745192 | 4.838534 |
| 13 | K562 | En09 | 506 | 468 | 3.467268 | 5.068690 | 2.110274 | 5.974026 |
| 14 | GM12878 | En19 | 506 | 441 | 2.143620 | 3.022906 | 1.441757 | 3.617175 |
| 15 | HepG2 | En21 | 506 | 358 | 3.975907 | 4.856442 | 3.332114 | 5.421741 |
| 16 | GM12878 | En21 | 506 | 358 | 2.472164 | 3.294946 | 1.554986 | 3.785158 |
| 17 | SK-N-SH | En21 | 506 | 358 | 4.595334 | 5.937682 | 3.714704 | 6.494797 |
| 18 | K562 | En21 | 506 | 358 | 4.400622 | 6.059032 | 3.176743 | 6.756889 |
| 19 | GM12878 | En11 | 506 | 241 | -0.079263 | 0.864637 | -1.320929 | 1.480046 |
| 20 | GM12878 | En02 | 506 | 391 | -0.383248 | 0.487751 | -1.272470 | 1.281518 |

## Context recommendation

Carry forward **SK-N-SH/En02 (ρ=0.570); HepG2/En02 (ρ=0.531); K562/En02 (ρ=0.506); GM12878/En09 (ρ=0.481)** as the primary context in each cell. The explicit descriptive rule is the strongest positive Spearman association per cell, requiring positive Pearson association too. Retain other concordantly positive contexts as separate secondary analyses; do not average them into the primary measurements. Nonpositive or undefined associations are not prioritized for REST-dependent metrics. The global ranking gives the order for follow-up across cells. This is prioritization on the observed assay, not held-out validation or a causal proof of REST activity.

En02 has a near-zero NegCtrl baseline and was the source study's background control enhancer. Carry those high-correlation En02 contexts as sequence-response arms, not as evidence of a strong ON state. Also carry En19 separately in all four cells for active-enhancer follow-up, alongside GM12878/En09. En19 combines positive score associations with higher baseline expression; a gate design must evaluate both response and baseline rather than correlation alone.

A population median gap and a within-motif score correlation answer different questions: a small or reversed overall gap need not imply no score response among canonical motifs. Baseline subtraction changes the interpretation and zero point; within one context it cannot manufacture correlation because it subtracts the same constant from every activity. Explicit on/off conditions and a measurement-scale definition are still required before interpreting dynamic range or leakiness as gate performance.

## Coordinates, motif scoring and missingness

| coordinate_status | elements |
| --- | --- |
| failed-to-lift | 4 |
| lifted+mismatch | 47 |
| lifted+verified | 12815 |
| no_verified_interval_for_control | 506 |

Only sequence-verified hg38 intervals from elements_hg38.csv populate hg38_chrom/start/end/strand (zero-based, half-open). Native lift failures and sequence mismatches remain with missing hg38 coordinates and their audit status. NegCtrl source records lack complete intervals and are outside the native lift catalog; their coordinates are not reconstructed from IDs. All these rows still contribute measured activities and control baselines as appropriate.

fimo_score is the validated MA0138.2 score of the canonical 21 bp site at zero-based inclusive offsets (90,110); above_m_value is score ≥20.86. All canonical scores must be present. For noMotif and NegCtrl there is no defined canonical site: score and boolean stay missing with score_status=not_applicable_no_canonical_site. No whole-element score is silently substituted. Missingness flags cover activity, padj, baseline, repression, coordinates and score. Missing scores do not mean below threshold.

eligible_for_conservation marks verified hg38 intervals for a later phyloP join. No phyloP values are computed or imputed by this module; production track selection and extraction remain separate work.

## Reproduction

Run `make dataset PYTHON=.venv/bin/python`. This is offline and consumes the cached GEO archive, author tables, validated canonical scores, verified hg38 catalog and lift audit. It does not run upstream pipelines or change the threshold. Input and output SHA-256 hashes are in data/processed/analysis_dataset_manifest.json. The measured two-run comparison is [recorded separately](analysis_dataset_reproducibility.json). No data are staged or committed.
