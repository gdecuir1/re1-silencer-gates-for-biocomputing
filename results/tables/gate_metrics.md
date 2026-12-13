# Silencer–enhancer operating regions

**Usable contexts under the declared screen: HepG2/En19, K562/En09, K562/En11, K562/En19, SK-N-SH/En19.** This is a reporter operating-region screen, with individual sequence pairs ranked within each context.

## State definitions and source integrity

The canonical source contributes **168,720** element × cell × enhancer rows from **8,436** elements. Exact source key sets and row counts are asserted. Enhancers are never aggregated. GEO activity and published lfcSE must match the author tables exactly, including missingness; author padj is carried without significance filtering. The canonical rows are also checked against analysis_dataset.csv. Cached source hashes and the validated canonical score file are checked before calculation.

gate_metrics_allowed = true; the explicit continuous-analysis override remains in force. Published Figure 2B binary silencer labels are unverified and unused. The original gate finding is preserved.

ON is the observed activity of the exact same element's scrambled-motif construct; OFF is intact-element activity, in the SAME cell and enhancer. These names describe sequence states designed to alter REST binding; no REST occupancy was measured in this calculation. An element without a designed scrambled partner uses its same-context NegCtrl median as an explicitly marked baseline proxy. A designed partner with missing activity or a missing context stays missing; it is never replaced by NegCtrl. No activity is imputed.

## Scrambled coverage and pairing

**5,866/8,436 (69.54%)** canonical elements have a designed scrambled partner; **2,570** do not. **5,312** have at least one measured ON/OFF pair. Coverage is substantial but incomplete; the coverage table distinguishes library design from measured pairs and the NegCtrl fallback. The source populations `scrambled` and `scrambled,SNP` are both included; neither is silently omitted.

Pairing uses the exact published `_Ref` → `_Scr` identifier relation, with independent Table S2 oligo/alias verification, not coordinate-neighbor inference. All paired sequences have equal full-element length and identical flanks outside zero-based inclusive positions 90–111. The scored canonical core remains **(90,110)**. **4,082** pairs also change adjacent position 111; these are motif-region perturbations, not strictly core-only substitutions. All **5,866** scrambled canonical cores were rescored using the shared MA0138.2 FIMO procedure: **0** reach 20.86; maximum score **8.59184**. This supports disruption of the intended core, not absence of every possible motif elsewhere in the element.

| cell_type | enhancer | canonical_rows | designed_scrambled | partner_context_present | scrambled_on_measured | scrambled_both_measured | fallback_assigned | fallback_both_measured | missing_on | missing_off | missing_either | above_threshold | above_scrambled_both | above_fallback_both |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GM12878 | En02 | 8436 | 5866 | 5866 | 5293 | 4992 | 2570 | 2293 | 573 | 834 | 1151 | 1854 | 1051 | 489 |
| GM12878 | En09 | 8436 | 5866 | 5866 | 5509 | 5266 | 2570 | 2388 | 357 | 546 | 782 | 1854 | 1147 | 518 |
| GM12878 | En11 | 8436 | 5866 | 5866 | 4605 | 4101 | 2570 | 2009 | 1261 | 1809 | 2326 | 1854 | 825 | 414 |
| GM12878 | En19 | 8436 | 5866 | 5866 | 5399 | 5153 | 2570 | 2351 | 467 | 673 | 932 | 1854 | 1121 | 510 |
| GM12878 | En21 | 8436 | 5866 | 5866 | 5127 | 4779 | 2570 | 2230 | 739 | 1062 | 1427 | 1854 | 1000 | 471 |
| HepG2 | En02 | 8436 | 5866 | 5866 | 5293 | 4992 | 2570 | 2293 | 573 | 834 | 1151 | 1854 | 1051 | 489 |
| HepG2 | En09 | 8436 | 5866 | 5866 | 5509 | 5266 | 2570 | 2388 | 357 | 546 | 782 | 1854 | 1147 | 518 |
| HepG2 | En11 | 8436 | 5866 | 5866 | 4605 | 4101 | 2570 | 2009 | 1261 | 1809 | 2326 | 1854 | 825 | 414 |
| HepG2 | En19 | 8436 | 5866 | 5866 | 5399 | 5153 | 2570 | 2351 | 467 | 673 | 932 | 1854 | 1121 | 510 |
| HepG2 | En21 | 8436 | 5866 | 5866 | 5127 | 4779 | 2570 | 2230 | 739 | 1062 | 1427 | 1854 | 1000 | 471 |
| K562 | En02 | 8436 | 5866 | 5866 | 5293 | 4992 | 2570 | 2293 | 573 | 834 | 1151 | 1854 | 1051 | 489 |
| K562 | En09 | 8436 | 5866 | 5866 | 5509 | 5266 | 2570 | 2388 | 357 | 546 | 782 | 1854 | 1147 | 518 |
| K562 | En11 | 8436 | 5866 | 5866 | 4605 | 4101 | 2570 | 2009 | 1261 | 1809 | 2326 | 1854 | 825 | 414 |
| K562 | En19 | 8436 | 5866 | 5866 | 5399 | 5153 | 2570 | 2351 | 467 | 673 | 932 | 1854 | 1121 | 510 |
| K562 | En21 | 8436 | 5866 | 5866 | 5127 | 4779 | 2570 | 2230 | 739 | 1062 | 1427 | 1854 | 1000 | 471 |
| SK-N-SH | En02 | 8436 | 5866 | 5866 | 5293 | 4992 | 2570 | 2293 | 573 | 834 | 1151 | 1854 | 1051 | 489 |
| SK-N-SH | En09 | 8436 | 5866 | 5866 | 5509 | 5266 | 2570 | 2388 | 357 | 546 | 782 | 1854 | 1147 | 518 |
| SK-N-SH | En11 | 8436 | 5866 | 5866 | 4605 | 4101 | 2570 | 2009 | 1261 | 1809 | 2326 | 1854 | 825 | 414 |
| SK-N-SH | En19 | 8436 | 5866 | 5866 | 5399 | 5153 | 2570 | 2351 | 467 | 673 | 932 | 1854 | 1121 | 510 |
| SK-N-SH | En21 | 8436 | 5866 | 5866 | 5127 | 4779 | 2570 | 2230 | 739 | 1062 | 1427 | 1854 | 1000 | 471 |

| reference_type | reference_reason | rows |
| --- | --- | --- |
| NegCtrl | no_designed_partner | 51400 |
| scrambled | measured_scrambled_partner | 103732 |
| scrambled | partner_activity_missing | 13588 |

Full sources, the exact pairing catalog and all canonical rows are retained in `data/processed/gate_metrics_sources.csv`, `data/processed/gate_pair_catalog.csv` and `data/processed/gate_metrics.csv`. The per-row `reference_type`, `reference_reason`, `scrambled_id`, source construct IDs and uncertainty basis expose every reference choice.

## Metrics and units

- **dynamic_range = ON − OFF**, in log2 activity units. Positive values mean lower intact-element activity than its chosen ON reference.
- **leakiness = OFF activity**, in log2 normalized reporter-activity units. Lower is a tighter OFF state; there is no clipping, floor, exponentiation or baseline normalization.
- **separation = dynamic_range / sqrt((SE_ON² + SE_OFF²)/2)**, dimensionless. This is explicitly **uncertainty-standardized separation**, not a replicate-SD effect size or Cohen's d. The RMS gives equal weight to the two state variances and stays in log2 units.

For scrambled pairs, SE_ON and SE_OFF are the published DESeq log2FoldChange standard errors (`lfcSE`), verified against GEO. Raw RNA/DNA count replicates exist, but replicate activity on the fitted normalized scale and the pair covariance are not supplied. Treating raw counts, or SE × sqrt(replicate count), as a fitted-activity SD would invent a spread estimate. Thus separation ranks precision-standardized effects; it is neither a paired significance test nor a claim about replicate distribution overlap. A biological replicate-SD separation remains unavailable from these fitted summaries.

For NegCtrl fallback only, SE_ON is the sample SD (ddof=1) of **2,000** bootstrap medians of measured controls in that context, with seed **1729** combined deterministically with the context key. This estimates uncertainty of the control-population median, including control heterogeneity, not the uncertainty of an individual scrambled construct. The bootstrap does not fill missing activities. Fallback and scrambled precision rankings are therefore also compared separately.

Missing ON or OFF gives missing dynamic range, leakiness and separation. Missing standard error or zero pooled SE makes separation missing while preserving calculable dynamic range and leakiness. Negative dynamic range and negative OFF values are retained.

Observed computable dynamic ranges/leakiness values: **142,248**; missing pairs: **26,472**. Computable separations: **142,248**.

| separation_status | rows |
| --- | --- |
| measured | 142248 |
| missing_activity | 26472 |

## Operating-region screen

The explicit screening rule, specified before inspecting paired outcomes, is **median ON ≥1.00 log2 activity and median dynamic range ≥1.00 log2 units**. These correspond to a twofold normalized-activity level relative to the source assay's shared zero and a twofold ON/OFF ratio. They are engineering screening choices, not experimentally calibrated requirements. Absolute expression or transcript copy number cannot be inferred from this normalized assay scale.

All summaries use canonical FIMO **≥20.86** only. ON and dynamic-range medians use the identical complete-pair cohort within each context; median(ON−OFF) is computed per pair, not as a difference of independent medians. n_pairs and missing pairs are reported. The headline combines the explicitly chosen references; separate reference strata below show whether this changes the conclusion. A context verdict describes its median response and is not an assertion that every element passes.

| cell_type | enhancer | n_above | n_pairs | n_missing_pair | n_scrambled | n_NegCtrl | median_on | median_off | median_dynamic_range | verdict | scrambled_only_usable |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GM12878 | En02 | 1854 | 1540 | 314 | 1051 | 489 | 0.014298 | -0.095621 | 0.256057 | low_ON_and_low_range | False |
| GM12878 | En09 | 1854 | 1665 | 189 | 1147 | 518 | 1.892026 | 1.317124 | 0.764432 | low_dynamic_range | False |
| GM12878 | En11 | 1854 | 1239 | 615 | 825 | 414 | 0.474021 | 0.369870 | 0.229085 | low_ON_and_low_range | False |
| GM12878 | En19 | 1854 | 1631 | 223 | 1121 | 510 | 2.598984 | 1.966427 | 0.737860 | low_dynamic_range | False |
| GM12878 | En21 | 1854 | 1471 | 383 | 1000 | 471 | 2.918890 | 2.549843 | 0.570520 | low_dynamic_range | False |
| HepG2 | En02 | 1854 | 1540 | 314 | 1051 | 489 | 0.104707 | -1.373834 | 1.552428 | low_ON | False |
| HepG2 | En09 | 1854 | 1665 | 189 | 1147 | 518 | 2.807028 | 2.482758 | 0.606012 | low_dynamic_range | False |
| HepG2 | En11 | 1854 | 1239 | 615 | 825 | 414 | 0.649343 | -0.973537 | 1.705761 | low_ON | False |
| HepG2 | En19 | 1854 | 1631 | 223 | 1121 | 510 | 2.371066 | 1.390471 | 1.138982 | usable_screen | True |
| HepG2 | En21 | 1854 | 1471 | 383 | 1000 | 471 | 4.447825 | 4.239681 | 0.437380 | low_dynamic_range | False |
| K562 | En02 | 1854 | 1540 | 314 | 1051 | 489 | -0.021521 | -0.831146 | 0.908824 | low_ON_and_low_range | False |
| K562 | En09 | 1854 | 1665 | 189 | 1147 | 518 | 4.324276 | 3.526211 | 1.000902 | usable_screen | True |
| K562 | En11 | 1854 | 1239 | 615 | 825 | 414 | 1.189258 | -0.093798 | 1.435325 | usable_screen | True |
| K562 | En19 | 1854 | 1631 | 223 | 1121 | 510 | 2.654989 | 1.628676 | 1.223710 | usable_screen | True |
| K562 | En21 | 1854 | 1471 | 383 | 1000 | 471 | 5.236414 | 5.104416 | 0.510762 | low_dynamic_range | False |
| SK-N-SH | En02 | 1854 | 1540 | 314 | 1051 | 489 | 0.019782 | -1.836801 | 1.888590 | low_ON | False |
| SK-N-SH | En09 | 1854 | 1665 | 189 | 1147 | 518 | 3.403238 | 2.842293 | 0.865646 | low_dynamic_range | True |
| SK-N-SH | En11 | 1854 | 1239 | 615 | 825 | 414 | 0.722148 | -0.933014 | 1.751735 | low_ON | False |
| SK-N-SH | En19 | 1854 | 1631 | 223 | 1121 | 510 | 2.715021 | 1.501659 | 1.342678 | usable_screen | True |
| SK-N-SH | En21 | 1854 | 1471 | 383 | 1000 | 471 | 5.349708 | 5.087386 | 0.531282 | low_dynamic_range | False |

![Labelled operating-region plot](../figures/gate_operating_region.png)

[Vector PDF](../figures/gate_operating_region.pdf) · [Vector SVG](../figures/gate_operating_region.svg). The shaded upper-right region is the declared usable screen; black marker outlines identify passing contexts.

### Reference-specific medians (no enhancer aggregation)

| cell_type | enhancer | reference_type | n_pairs | median_on | median_dynamic_range |
| --- | --- | --- | --- | --- | --- |
| GM12878 | En02 | scrambled | 1051 | 0.156864 | 0.342363 |
| GM12878 | En02 | NegCtrl | 489 | 0.014298 | 0.095396 |
| GM12878 | En09 | scrambled | 1147 | 2.253894 | 0.863488 |
| GM12878 | En09 | NegCtrl | 518 | 1.892026 | 0.536424 |
| GM12878 | En11 | scrambled | 825 | 0.631680 | 0.308000 |
| GM12878 | En11 | NegCtrl | 414 | 0.474021 | 0.118167 |
| GM12878 | En19 | scrambled | 1121 | 2.847275 | 0.810156 |
| GM12878 | En19 | NegCtrl | 510 | 2.598984 | 0.523629 |
| GM12878 | En21 | scrambled | 1000 | 3.215368 | 0.628654 |
| GM12878 | En21 | NegCtrl | 471 | 2.918890 | 0.347994 |
| HepG2 | En02 | scrambled | 1051 | 0.181405 | 1.713105 |
| HepG2 | En02 | NegCtrl | 489 | 0.104707 | 1.222443 |
| HepG2 | En09 | scrambled | 1147 | 3.310154 | 0.742231 |
| HepG2 | En09 | NegCtrl | 518 | 2.800232 | 0.224016 |
| HepG2 | En11 | scrambled | 825 | 0.759819 | 1.831946 |
| HepG2 | En11 | NegCtrl | 414 | 0.649343 | 1.363807 |
| HepG2 | En19 | scrambled | 1121 | 2.689053 | 1.255455 |
| HepG2 | En19 | NegCtrl | 510 | 2.371066 | 0.840787 |
| HepG2 | En21 | scrambled | 1000 | 4.867312 | 0.521243 |
| HepG2 | En21 | NegCtrl | 471 | 4.447825 | 0.185889 |
| K562 | En02 | scrambled | 1051 | 0.074660 | 1.021769 |
| K562 | En02 | NegCtrl | 489 | -0.021521 | 0.717657 |
| K562 | En09 | scrambled | 1147 | 4.925517 | 1.117892 |
| K562 | En09 | NegCtrl | 518 | 4.324276 | 0.729315 |
| K562 | En11 | scrambled | 825 | 1.407920 | 1.558063 |
| K562 | En11 | NegCtrl | 414 | 1.189258 | 1.115547 |
| K562 | En19 | scrambled | 1121 | 3.245121 | 1.371965 |
| K562 | En19 | NegCtrl | 510 | 2.654989 | 0.901391 |
| K562 | En21 | scrambled | 1000 | 5.991952 | 0.622193 |
| K562 | En21 | NegCtrl | 471 | 5.236414 | 0.145472 |
| SK-N-SH | En02 | scrambled | 1051 | -0.007264 | 1.982087 |
| SK-N-SH | En02 | NegCtrl | 489 | 0.019782 | 1.765796 |
| SK-N-SH | En09 | scrambled | 1147 | 3.994155 | 1.030881 |
| SK-N-SH | En09 | NegCtrl | 518 | 3.403238 | 0.470384 |
| SK-N-SH | En11 | scrambled | 825 | 0.886352 | 1.883295 |
| SK-N-SH | En11 | NegCtrl | 414 | 0.722148 | 1.523763 |
| SK-N-SH | En19 | scrambled | 1121 | 3.084942 | 1.426407 |
| SK-N-SH | En19 | NegCtrl | 510 | 2.715021 | 1.057873 |
| SK-N-SH | En21 | scrambled | 1000 | 5.930265 | 0.612942 |
| SK-N-SH | En21 | NegCtrl | 471 | 5.349708 | 0.237018 |

### Verdict by context

- **GM12878/En02: low_ON_and_low_range** — both ON level and repression range are insufficient; median ON 0.01, range 0.26. Scrambled-only screen: does not pass.

- **GM12878/En09: low_dynamic_range** — insufficient repression range; median ON 1.89, range 0.76. Scrambled-only screen: does not pass.

- **GM12878/En11: low_ON_and_low_range** — both ON level and repression range are insufficient; median ON 0.47, range 0.23. Scrambled-only screen: does not pass.

- **GM12878/En19: low_dynamic_range** — insufficient repression range; median ON 2.60, range 0.74. Scrambled-only screen: does not pass.

- **GM12878/En21: low_dynamic_range** — insufficient repression range; median ON 2.92, range 0.57. Scrambled-only screen: does not pass.

- **HepG2/En02: low_ON** — insufficient ON level; median ON 0.10, range 1.55. Scrambled-only screen: does not pass.

- **HepG2/En09: low_dynamic_range** — insufficient repression range; median ON 2.81, range 0.61. Scrambled-only screen: does not pass.

- **HepG2/En11: low_ON** — insufficient ON level; median ON 0.65, range 1.71. Scrambled-only screen: does not pass.

- **HepG2/En19: usable_screen** — adequate ON and dynamic range under the declared screen; median ON 2.37, range 1.14. Scrambled-only screen: passes.

- **HepG2/En21: low_dynamic_range** — insufficient repression range; median ON 4.45, range 0.44. Scrambled-only screen: does not pass.

- **K562/En02: low_ON_and_low_range** — both ON level and repression range are insufficient; median ON -0.02, range 0.91. Scrambled-only screen: does not pass.

- **K562/En09: usable_screen** — adequate ON and dynamic range under the declared screen; median ON 4.32, range 1.00. Scrambled-only screen: passes.

- **K562/En11: usable_screen** — adequate ON and dynamic range under the declared screen; median ON 1.19, range 1.44. Scrambled-only screen: passes.

- **K562/En19: usable_screen** — adequate ON and dynamic range under the declared screen; median ON 2.65, range 1.22. Scrambled-only screen: passes.

- **K562/En21: low_dynamic_range** — insufficient repression range; median ON 5.24, range 0.51. Scrambled-only screen: does not pass.

- **SK-N-SH/En02: low_ON** — insufficient ON level; median ON 0.02, range 1.89. Scrambled-only screen: does not pass.

- **SK-N-SH/En09: low_dynamic_range** — insufficient repression range; median ON 3.40, range 0.87. Scrambled-only screen: passes.

- **SK-N-SH/En11: low_ON** — insufficient ON level; median ON 0.72, range 1.75. Scrambled-only screen: does not pass.

- **SK-N-SH/En19: usable_screen** — adequate ON and dynamic range under the declared screen; median ON 2.72, range 1.34. Scrambled-only screen: passes.

- **SK-N-SH/En21: low_dynamic_range** — insufficient repression range; median ON 5.35, range 0.53. Scrambled-only screen: does not pass.

**Borderline: K562/En09** has median ON 4.324276 and range 1.000902; it lies within 0.05 log2 units of a screening boundary. Treat its passing label as cutoff-sensitive.

**Reference-dependent: SK-N-SH/En09** has all-reference range 0.865646 versus scrambled-only range 1.030881. The screen verdict changes with reference composition. Retain the scrambled-only result as a separate follow-up cohort.

Low_ON and low_dynamic_range refer to failure of the declared cutoffs, not proof of literally zero expression or zero repression. En21 must be judged from the paired, above-threshold measurements here: the motif-versus-noMotif population gap used in the dataset report is a different contrast and cannot decide this operating-region question.

### Sensitivity to screening choices

| min_on | min_dynamic_range | n_usable | contexts |
| --- | --- | --- | --- |
| 0.000000 | 0.000000 | 19 | GM12878/En02, GM12878/En09, GM12878/En11, GM12878/En19, GM12878/En21, HepG2/En02, HepG2/En09, HepG2/En11, HepG2/En19, HepG2/En21, K562/En09, K562/En11, K562/En19, K562/En21, SK-N-SH/En02, SK-N-SH/En09, SK-N-SH/En11, SK-N-SH/En19, SK-N-SH/En21 |
| 0.000000 | 0.500000 | 16 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En02, HepG2/En09, HepG2/En11, HepG2/En19, K562/En09, K562/En11, K562/En19, K562/En21, SK-N-SH/En02, SK-N-SH/En09, SK-N-SH/En11, SK-N-SH/En19, SK-N-SH/En21 |
| 0.000000 | 1.000000 | 9 | HepG2/En02, HepG2/En11, HepG2/En19, K562/En09, K562/En11, K562/En19, SK-N-SH/En02, SK-N-SH/En11, SK-N-SH/En19 |
| 0.000000 | 1.500000 | 4 | HepG2/En02, HepG2/En11, SK-N-SH/En02, SK-N-SH/En11 |
| 0.000000 | 2.000000 | 0 |  |
| 0.500000 | 0.000000 | 15 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En11, HepG2/En19, HepG2/En21, K562/En09, K562/En11, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En11, SK-N-SH/En19, SK-N-SH/En21 |
| 0.500000 | 0.500000 | 14 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En11, HepG2/En19, K562/En09, K562/En11, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En11, SK-N-SH/En19, SK-N-SH/En21 |
| 0.500000 | 1.000000 | 7 | HepG2/En11, HepG2/En19, K562/En09, K562/En11, K562/En19, SK-N-SH/En11, SK-N-SH/En19 |
| 0.500000 | 1.500000 | 2 | HepG2/En11, SK-N-SH/En11 |
| 0.500000 | 2.000000 | 0 |  |
| 1.000000 | 0.000000 | 13 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En19, HepG2/En21, K562/En09, K562/En11, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En19, SK-N-SH/En21 |
| 1.000000 | 0.500000 | 12 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En19, K562/En09, K562/En11, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En19, SK-N-SH/En21 |
| 1.000000 | 1.000000 | 5 | HepG2/En19, K562/En09, K562/En11, K562/En19, SK-N-SH/En19 |
| 1.000000 | 1.500000 | 0 |  |
| 1.000000 | 2.000000 | 0 |  |
| 1.500000 | 0.000000 | 12 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En19, HepG2/En21, K562/En09, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En19, SK-N-SH/En21 |
| 1.500000 | 0.500000 | 11 | GM12878/En09, GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En19, K562/En09, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En19, SK-N-SH/En21 |
| 1.500000 | 1.000000 | 4 | HepG2/En19, K562/En09, K562/En19, SK-N-SH/En19 |
| 1.500000 | 1.500000 | 0 |  |
| 1.500000 | 2.000000 | 0 |  |
| 2.000000 | 0.000000 | 11 | GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En19, HepG2/En21, K562/En09, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En19, SK-N-SH/En21 |
| 2.000000 | 0.500000 | 10 | GM12878/En19, GM12878/En21, HepG2/En09, HepG2/En19, K562/En09, K562/En19, K562/En21, SK-N-SH/En09, SK-N-SH/En19, SK-N-SH/En21 |
| 2.000000 | 1.000000 | 4 | HepG2/En19, K562/En09, K562/En19, SK-N-SH/En19 |
| 2.000000 | 1.500000 | 0 |  |
| 2.000000 | 2.000000 | 0 |  |

The zero-cutoff row uses strictly positive ON and range. Other rows use inclusive cutoffs. Contexts are not relabelled by searching this grid for a preferred result.

## Per-element rankings within usable contexts

**Headline rankings use measured scrambled pairs only.** The [scrambled-only ranking](gate_metrics_scrambled_rankings.csv) and [separate fallback ranking](gate_metrics_fallback_rankings.csv) recompute all ranks within context and reference type. The [full CSV](gate_metrics_rankings.csv) retains both groups and its existing columns; rank columns now refer to their own reference stratum, not a competition between the two references. All activity and metric values are unchanged. Ties use element ID for deterministic ordinal ranks.

NegCtrl fallback rows share a context-wide ON value, so their dynamic range is baseline minus OFF rather than an element-specific scrambled perturbation; the two reference groups are not directly comparable.

Report tables retain only **leakiness (= OFF activity, log2)** and omit the duplicate off_activity column. Both names remain in the CSV schema for compatibility. No composite score is constructed; individual values can be negative or below screen cutoffs even within a passing context.

### Rank agreement

Top sets are taken independently for each metric within each context. The table reports dynamic-range versus separation overlap, its fraction of the smaller available top set, and agreement when restricting both rankings to rows with calculable separation. Dynamic-range versus lowest-leakiness overlap is also shown. Fewer than 25 eligible rows uses all available rows; unavailable comparisons are labelled, never scored zero. An overlap below half is explicitly called low agreement; this descriptive rule does not authorize a composite score.

| cell_type | enhancer | reference_type | n_dynamic_range | n_separation | top_dr_n | top_separation_n | overlap_dr_separation | overlap_fraction | common_eligible_overlap | overlap_dr_low_leakiness | spearman_dr_separation | agreement |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| HepG2 | En19 | scrambled | 1121 | 1121 | 25 | 25 | 10 | 0.400000 | 10 | 7 | 0.903425 | low_top_rank_agreement |
| K562 | En09 | scrambled | 1147 | 1147 | 25 | 25 | 11 | 0.440000 | 11 | 1 | 0.952858 | low_top_rank_agreement |
| K562 | En11 | scrambled | 825 | 825 | 25 | 25 | 11 | 0.440000 | 11 | 6 | 0.861668 | low_top_rank_agreement |
| K562 | En19 | scrambled | 1121 | 1121 | 25 | 25 | 15 | 0.600000 | 15 | 1 | 0.910171 | at_least_half_overlap |
| SK-N-SH | En19 | scrambled | 1121 | 1121 | 25 | 25 | 9 | 0.360000 | 9 | 3 | 0.851412 | low_top_rank_agreement |

**Low scrambled-only top-rank agreement contexts: HepG2/En19, K562/En09, K562/En11, SK-N-SH/En19.** Keep the metrics separate: large effects, low OFF activity and precise effects need not select the same sequences.

## Primary scrambled-paired top 25

### HepG2/En19: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr10:98841488-98841688_Ref | 3.139318 | 5.041634 | -1.902316 | 18.673794 | 47 | 31.326500 |
| 2 | REST_chr11:122852576-122852776_Ref | 5.949261 | 5.037577 | 0.911684 | 26.034834 | 3 | 30.714300 |
| 3 | REST_chr16:22652468-22652668_Ref | 2.044256 | 4.542332 | -2.498076 | 8.920924 | 367 | 23.387800 |
| 4 | REST_chr3:44574417-44574617_Ref | 2.757926 | 4.504067 | -1.746142 | 8.041582 | 421 | 28.479600 |
| 5 | REST_chr22:31198822-31199022_Ref | 5.210570 | 4.485121 | 0.725449 | 11.333508 | 231 | 28.255100 |
| 6 | REST_chr1:3418759-3418959_Ref | 5.540116 | 4.457852 | 1.082264 | 24.952635 | 5 | 26.153100 |
| 7 | REST_chr1:6221783-6221983_Ref | 4.585307 | 4.341996 | 0.243312 | 22.658776 | 15 | 29.530600 |
| 8 | REST_chr1:112715047-112715247_Ref | 2.723311 | 4.271741 | -1.548430 | 8.951697 | 364 | 26.510200 |
| 9 | REST_chr1:6305216-6305416_Ref | 5.392787 | 4.234254 | 1.158533 | 8.933597 | 366 | 31.040800 |
| 10 | REST_chr2:219826608-219826808_Ref | 3.668312 | 4.192264 | -0.523952 | 23.381177 | 12 | 26.846900 |
| 11 | REST_chr19:36370786-36370986_Ref | 2.554980 | 4.191032 | -1.636051 | 16.870761 | 78 | 30.714300 |
| 12 | REST_chr3:131753901-131754101_Ref | 5.644904 | 4.179598 | 1.465306 | 23.907202 | 10 | 26.020400 |
| 13 | REST_chr6:35772981-35773181_Ref | 6.910244 | 4.173468 | 2.736776 | 14.211305 | 144 | 28.071400 |
| 14 | REST_chr7:104192652-104192852_Ref | 2.279981 | 4.117590 | -1.837609 | 11.056927 | 252 | 30.061200 |
| 15 | REST_chr19:2123805-2124005_Ref | 3.887983 | 4.109744 | -0.221761 | 16.058968 | 98 | 26.765300 |
| 16 | REST_chr19:3244100-3244300_Ref | 5.089866 | 4.106221 | 0.983645 | 22.098917 | 17 | 28.877600 |
| 17 | REST_chr3:11006364-11006564_Ref | 3.193621 | 4.049364 | -0.855743 | 20.846243 | 23 | 27.244900 |
| 18 | REST_chr22:45371515-45371715_Ref | 3.963225 | 4.025216 | -0.061992 | 20.816291 | 24 | 30.081600 |
| 19 | REST_chr15:70268814-70269014_Ref | 1.771385 | 3.940268 | -2.168883 | 9.574568 | 330 | 27.193900 |
| 20 | REST_chr22:34810949-34811149_Ref | 2.636421 | 3.928986 | -1.292565 | 12.023946 | 213 | 22.846900 |
| 21 | REST_chr12:110174534-110174734_Ref | 2.778220 | 3.920387 | -1.142167 | 17.054037 | 75 | 28.653100 |
| 22 | REST_chr21:47065841-47066041_Ref | 3.361214 | 3.885487 | -0.524273 | 14.736396 | 131 | 28.163300 |
| 23 | REST_chr19:46455898-46456098_Ref | 3.379042 | 3.841097 | -0.462055 | 24.043903 | 9 | 29.408200 |
| 24 | REST_chr1:95850221-95850421_Ref | 3.685154 | 3.840945 | -0.155791 | 16.084121 | 96 | 29.387800 |
| 25 | REST_chr20:42876893-42877093_Ref | 3.845697 | 3.811982 | 0.033714 | 22.977973 | 13 | 28.785700 |

### K562/En09: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr19:36370786-36370986_Ref | 5.891249 | 5.939663 | -0.048414 | 35.540235 | 7 | 30.714300 |
| 2 | REST_chr22:45371515-45371715_Ref | 6.165593 | 5.058439 | 1.107154 | 38.213615 | 3 | 30.081600 |
| 3 | REST_chr11:122852576-122852776_Ref | 7.409599 | 5.043392 | 2.366207 | 36.996201 | 5 | 30.714300 |
| 4 | REST_chr19:57149398-57149598_Ref | 5.325823 | 5.040815 | 0.285008 | 25.695113 | 67 | 29.183700 |
| 5 | REST_chr12:2861851-2862051_Ref | 5.510726 | 4.820137 | 0.690590 | 27.181253 | 50 | 28.469400 |
| 6 | REST_chr10:98841488-98841688_Ref | 5.760598 | 4.583942 | 1.176656 | 36.440216 | 6 | 31.326500 |
| 7 | REST_chr1:6112575-6112775_Ref | 5.768003 | 4.381267 | 1.386736 | 31.451641 | 22 | 29.806100 |
| 8 | REST_chr3:131753901-131754101_Ref | 6.685092 | 4.357044 | 2.328048 | 33.805527 | 14 | 26.020400 |
| 9 | REST_chr9:134674668-134674868_Ref | 5.362883 | 4.303330 | 1.059552 | 37.155260 | 4 | 32.928600 |
| 10 | REST_chr9:133061006-133061206_Ref | 5.695141 | 4.268201 | 1.426940 | 18.383672 | 185 | 28.285700 |
| 11 | REST_chr21:47065841-47066041_Ref | 5.559943 | 4.219295 | 1.340648 | 35.160278 | 9 | 28.163300 |
| 12 | REST_chr20:30556302-30556502_Ref | 7.329665 | 4.175083 | 3.154583 | 29.878069 | 26 | 30.602000 |
| 13 | REST_chr8:65292549-65292749_Ref | 5.364109 | 4.174063 | 1.190046 | 27.662575 | 45 | 30.530600 |
| 14 | REST_chr19:2123805-2124005_Ref | 6.638254 | 4.136457 | 2.501797 | 27.890231 | 43 | 26.765300 |
| 15 | REST_chr20:47139794-47139994_Ref | 4.355644 | 4.053981 | 0.301662 | 17.913887 | 199 | 27.479600 |
| 16 | REST_chr8:41753488-41753688_Ref | 7.836446 | 4.044822 | 3.791624 | 24.024564 | 86 | 31.949000 |
| 17 | REST_chr4:8582350-8582550_Ref | 7.411288 | 4.031019 | 3.380270 | 29.650456 | 27 | 31.520400 |
| 18 | REST_chr12:11653592-11653792_Ref | 6.130491 | 4.027970 | 2.102521 | 24.634890 | 78 | 29.673500 |
| 19 | REST_chr11:1260175-1260375_Ref | 6.690598 | 4.016632 | 2.673966 | 38.407394 | 1 | 31.071400 |
| 20 | REST_chr5:16178976-16179176_Ref | 7.509506 | 3.983295 | 3.526211 | 38.378476 | 2 | 30.734700 |
| 21 | REST_chr7:150681069-150681269_Ref | 5.701209 | 3.966970 | 1.734239 | 27.875482 | 44 | 28.153100 |
| 22 | REST_chr3:38847347-38847547_Ref | 4.703187 | 3.954932 | 0.748255 | 19.051697 | 170 | 24.000000 |
| 23 | REST_chr3:68355810-68356010_Ref | 4.574254 | 3.918921 | 0.655333 | 20.494320 | 136 | 26.612200 |
| 24 | REST_chr14:93380497-93380697_Ref | 5.952997 | 3.867057 | 2.085941 | 26.898824 | 52 | 29.316300 |
| 25 | REST_chr8:56015468-56015668_Ref | 7.136008 | 3.846542 | 3.289466 | 30.801106 | 23 | 30.377600 |

### K562/En11: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr1:3418759-3418959_Ref | 6.882534 | 7.155126 | -0.272592 | 16.708740 | 2 | 26.153100 |
| 2 | REST_chr22:27850870-27851070_Ref | 4.008161 | 6.458961 | -2.450801 | 6.001967 | 80 | 22.663300 |
| 3 | REST_chr11:122852576-122852776_Ref | 5.672068 | 6.333263 | -0.661195 | 12.852157 | 8 | 30.714300 |
| 4 | REST_chr22:45371515-45371715_Ref | 3.961087 | 6.050683 | -2.089596 | 8.811921 | 19 | 30.081600 |
| 5 | REST_chr5:165936207-165936407_Ref | 2.256070 | 5.963547 | -3.707477 | 4.843859 | 132 | 28.295900 |
| 6 | REST_chr11:123524685-123524885_Ref | 7.162640 | 5.935328 | 1.227312 | 24.340129 | 1 | 23.030600 |
| 7 | REST_chr3:44574417-44574617_Ref | 2.727135 | 5.916898 | -3.189763 | 5.735511 | 86 | 28.479600 |
| 8 | REST_chr4:8582350-8582550_Ref | 5.334288 | 5.888857 | -0.554568 | 3.625172 | 239 | 31.520400 |
| 9 | REST_chr16:2765548-2765748_Ref | 7.393478 | 5.796147 | 1.597331 | 15.745016 | 5 | 32.398000 |
| 10 | REST_chr6:34100403-34100603_Ref | 1.560280 | 5.556501 | -3.996221 | 4.770613 | 139 | 27.398000 |
| 11 | REST_chr3:10636661-10636861_Ref | 5.219740 | 5.468903 | -0.249163 | 15.970126 | 3 | 24.428600 |
| 12 | REST_chr14:93389777-93389977_Ref | 4.335109 | 5.340147 | -1.005039 | 10.975343 | 10 | 31.438800 |
| 13 | REST_chr11:74925502-74925702_Ref | 3.709978 | 5.199990 | -1.490011 | 10.858640 | 11 | 32.234700 |
| 14 | REST_chr16:10989290-10989490_Ref | 3.491960 | 5.178656 | -1.686696 | 9.183623 | 18 | 32.020400 |
| 15 | REST_chr7:104268084-104268284_Ref | 1.507549 | 5.154899 | -3.647350 | 3.761584 | 226 | 26.489800 |
| 16 | REST_chr20:5892259-5892459_Ref | 3.471691 | 5.121519 | -1.649829 | 2.126841 | 480 | 30.530600 |
| 17 | REST_chr19:17792471-17792671_Ref | 2.749258 | 4.884257 | -2.134999 | 4.839930 | 133 | 32.398000 |
| 18 | REST_chr1:204806700-204806900_Ref | 2.924056 | 4.814134 | -1.890078 | 6.635143 | 61 | 24.714300 |
| 19 | REST_chr10:98841488-98841688_Ref | 3.486189 | 4.801258 | -1.315070 | 7.961619 | 28 | 31.326500 |
| 20 | REST_chr8:65292549-65292749_Ref | 2.633955 | 4.793124 | -2.159169 | 5.964982 | 81 | 30.530600 |
| 21 | REST_chr19:36370786-36370986_Ref | 4.143327 | 4.775738 | -0.632411 | 10.265830 | 13 | 30.714300 |
| 22 | REST_chr3:131753901-131754101_Ref | 5.973352 | 4.770800 | 1.202552 | 15.475748 | 6 | 26.020400 |
| 23 | REST_chr19:13574223-13574423_Ref | 1.198105 | 4.763413 | -3.565309 | 2.051744 | 494 | 28.744900 |
| 24 | REST_chr2:13400640-13400840_Ref | 3.123169 | 4.691062 | -1.567893 | 3.694059 | 231 | 23.663300 |
| 25 | REST_chr10:133868153-133868353_Ref | 3.623856 | 4.652536 | -1.028680 | 5.452667 | 100 | 27.806100 |

### K562/En19: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr11:122852576-122852776_Ref | 7.617377 | 7.482077 | 0.135300 | 35.207065 | 2 | 30.714300 |
| 2 | REST_chr1:3418759-3418959_Ref | 7.695809 | 6.177510 | 1.518299 | 34.042310 | 4 | 26.153100 |
| 3 | REST_chr6:35772981-35773181_Ref | 8.364742 | 5.874285 | 2.490457 | 18.597889 | 81 | 28.071400 |
| 4 | REST_chr19:36370786-36370986_Ref | 4.983855 | 5.712140 | -0.728285 | 22.641524 | 33 | 30.714300 |
| 5 | REST_chr22:45371515-45371715_Ref | 5.376188 | 5.484045 | -0.107857 | 26.337811 | 20 | 30.081600 |
| 6 | REST_chr3:131753901-131754101_Ref | 6.257038 | 5.315720 | 0.941318 | 28.702181 | 11 | 26.020400 |
| 7 | REST_chr19:3244100-3244300_Ref | 6.288327 | 5.216131 | 1.072196 | 26.882651 | 18 | 28.877600 |
| 8 | REST_chr11:74925502-74925702_Ref | 5.840890 | 5.204790 | 0.636100 | 38.503005 | 1 | 32.234700 |
| 9 | REST_chr2:219826608-219826808_Ref | 4.740819 | 5.169716 | -0.428897 | 26.417980 | 19 | 26.846900 |
| 10 | REST_chr10:98841488-98841688_Ref | 3.963765 | 5.117672 | -1.153906 | 18.396128 | 88 | 31.326500 |
| 11 | REST_chr12:53135253-53135453_Ref | 5.025827 | 5.114810 | -0.088983 | 21.011229 | 52 | 27.091800 |
| 12 | REST_chr5:16178976-16179176_Ref | 5.940347 | 5.088138 | 0.852209 | 32.633206 | 6 | 30.734700 |
| 13 | REST_chr1:6221783-6221983_Ref | 5.682072 | 5.007059 | 0.675013 | 24.967891 | 26 | 29.530600 |
| 14 | REST_chr12:131795772-131795972_Ref | 6.239827 | 4.928432 | 1.311394 | 30.958385 | 7 | 27.795900 |
| 15 | REST_chr20:42876893-42877093_Ref | 4.755276 | 4.913442 | -0.158165 | 27.916734 | 13 | 28.785700 |
| 16 | REST_chr12:110174534-110174734_Ref | 3.905090 | 4.834846 | -0.929756 | 19.971848 | 66 | 28.653100 |
| 17 | REST_chr9:132552811-132553011_Ref | 4.785635 | 4.834811 | -0.049176 | 27.724740 | 14 | 24.857100 |
| 18 | REST_chr12:132131208-132131408_Ref | 4.936595 | 4.773063 | 0.163532 | 24.291327 | 27 | 27.795900 |
| 19 | REST_chr22:31198822-31199022_Ref | 5.581411 | 4.740935 | 0.840476 | 11.426185 | 259 | 28.255100 |
| 20 | REST_chr3:10636661-10636861_Ref | 5.518860 | 4.666775 | 0.852085 | 28.860136 | 10 | 24.428600 |
| 21 | REST_chr1:6112575-6112775_Ref | 4.901758 | 4.662114 | 0.239644 | 27.571928 | 15 | 29.806100 |
| 22 | REST_chr14:78996498-78996698_Ref | 5.507330 | 4.591786 | 0.915545 | 28.066176 | 12 | 28.275500 |
| 23 | REST_chr8:41753488-41753688_Ref | 5.584154 | 4.518793 | 1.065361 | 16.241921 | 132 | 31.949000 |
| 24 | REST_chr8:142577141-142577341_Ref | 4.741732 | 4.511667 | 0.230065 | 22.042474 | 39 | 31.428600 |
| 25 | REST_chr4:6364741-6364941_Ref | 5.071337 | 4.493461 | 0.577876 | 25.784798 | 23 | 31.122400 |

### SK-N-SH/En19: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr22:31198822-31199022_Ref | 6.095788 | 6.046934 | 0.048854 | 14.213892 | 149 | 28.255100 |
| 2 | REST_chr11:122852576-122852776_Ref | 6.744341 | 5.946746 | 0.797595 | 29.746497 | 3 | 30.714300 |
| 3 | REST_chr19:2123805-2124005_Ref | 5.159832 | 5.562500 | -0.402668 | 20.662740 | 37 | 26.765300 |
| 4 | REST_chr1:112715047-112715247_Ref | 3.985626 | 5.215464 | -1.229838 | 10.585285 | 308 | 26.510200 |
| 5 | REST_chr1:3418759-3418959_Ref | 6.317652 | 5.187221 | 1.130431 | 28.548029 | 5 | 26.153100 |
| 6 | REST_chr19:36370786-36370986_Ref | 4.041337 | 5.068730 | -1.027394 | 20.143675 | 47 | 30.714300 |
| 7 | REST_chr15:74583900-74584100_Ref | 3.982077 | 5.031054 | -1.048977 | 15.689256 | 106 | 29.857100 |
| 8 | REST_chr18:47424931-47425131_Ref | 4.238968 | 5.029048 | -0.790079 | 13.343525 | 185 | 32.020400 |
| 9 | REST_chr3:131753901-131754101_Ref | 5.723999 | 4.900948 | 0.823052 | 26.769091 | 6 | 26.020400 |
| 10 | REST_chr1:210900036-210900236_Ref | 3.845019 | 4.895737 | -1.050718 | 15.004710 | 124 | 27.959200 |
| 11 | REST_chr3:50563550-50563750_Ref | 4.279867 | 4.892827 | -0.612960 | 22.708440 | 21 | 26.816300 |
| 12 | REST_chr6:35772981-35773181_Ref | 7.754287 | 4.846946 | 2.907341 | 16.065349 | 100 | 28.071400 |
| 13 | REST_chr12:3441461-3441661_Ref | 5.060031 | 4.845683 | 0.214348 | 13.549032 | 174 | 21.112200 |
| 14 | REST_chr12:110174534-110174734_Ref | 3.919808 | 4.841682 | -0.921874 | 20.462544 | 40 | 28.653100 |
| 15 | REST_chr19:3244100-3244300_Ref | 5.810410 | 4.833181 | 0.977229 | 25.226654 | 11 | 28.877600 |
| 16 | REST_chr2:153806759-153806959_Ref | 2.223711 | 4.761047 | -2.537336 | 3.119589 | 873 | 26.265300 |
| 17 | REST_chr19:55028781-55028981_Ref | 4.120130 | 4.751493 | -0.631363 | 23.735228 | 18 | 28.061200 |
| 18 | REST_chr1:6305216-6305416_Ref | 5.786295 | 4.698288 | 1.088007 | 9.420717 | 370 | 31.040800 |
| 19 | REST_chr15:53364464-53364664_Ref | 4.801274 | 4.671367 | 0.129907 | 24.948527 | 13 | 27.295900 |
| 20 | REST_chr13:27441692-27441892_Ref | 3.681899 | 4.640660 | -0.958761 | 10.440310 | 313 | 27.142900 |
| 21 | REST_chr22:42690479-42690679_Ref | 4.890890 | 4.547318 | 0.343572 | 25.677292 | 8 | 25.357100 |
| 22 | REST_chr3:44574417-44574617_Ref | 2.235301 | 4.436578 | -2.201276 | 7.334938 | 510 | 28.479600 |
| 23 | REST_chr2:219826608-219826808_Ref | 4.909090 | 4.360270 | 0.548820 | 24.617594 | 15 | 26.846900 |
| 24 | REST_chr16:59198465-59198665_Ref | 3.575509 | 4.352435 | -0.776926 | 8.978010 | 389 | 27.163300 |
| 25 | REST_chr14:82542013-82542213_Ref | 2.685921 | 4.239277 | -1.553357 | 11.319998 | 276 | 29.969400 |

## Separate NegCtrl fallback top 25

### HepG2/En19: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr11:61334731-61334931_Ref | 2.371066 | 4.897384 | -2.526318 | 19.444381 | 2 | 30.040800 |
| 2 | REST_chr11:66189131-66189331_Ref | 2.371066 | 4.894628 | -2.523562 | 15.063807 | 17 | 28.622400 |
| 3 | REST_chr8:80149566-80149766_Ref | 2.371066 | 4.819223 | -2.448157 | 8.141037 | 135 | 25.663300 |
| 4 | REST_chr20:36255481-36255681_Ref | 2.371066 | 3.990437 | -1.619371 | 11.748198 | 54 | 31.071400 |
| 5 | REST_chr1:202662181-202662381_Ref | 2.371066 | 3.971656 | -1.600590 | 18.648866 | 4 | 29.653100 |
| 6 | REST_chr5:152655808-152656008_Ref | 2.371066 | 3.737078 | -1.366012 | 5.706908 | 208 | 28.632700 |
| 7 | REST_chr4:6548404-6548604_Ref | 2.371066 | 3.494971 | -1.123905 | 14.739327 | 20 | 23.602000 |
| 8 | REST_chr19:45017051-45017251_Ref | 2.371066 | 3.358907 | -0.987841 | 9.076674 | 106 | 24.244900 |
| 9 | REST_chr19:34231803-34232003_Ref | 2.371066 | 3.326035 | -0.954969 | 18.022629 | 6 | 29.632700 |
| 10 | REST_chr6:99105742-99105942_Ref | 2.371066 | 3.304014 | -0.932948 | 6.599708 | 179 | 24.459200 |
| 11 | REST_chr4:180018995-180019195_Ref | 2.371066 | 3.277595 | -0.906529 | 9.328871 | 101 | 29.438800 |
| 12 | REST_chr19:13552784-13552984_Ref | 2.371066 | 3.223220 | -0.852154 | 10.619800 | 69 | 31.989800 |
| 13 | REST_chr19:7627790-7627990_Ref | 2.371066 | 3.209398 | -0.838332 | 14.091650 | 25 | 26.459200 |
| 14 | REST_chr1:175712205-175712405_Ref | 2.371066 | 3.161346 | -0.790280 | 5.522670 | 214 | 24.622400 |
| 15 | REST_chr15:74557475-74557675_Ref | 2.371066 | 3.131106 | -0.760040 | 9.583995 | 96 | 29.326500 |
| 16 | REST_chr16:83735233-83735433_Ref | 2.371066 | 3.123922 | -0.752856 | 13.486925 | 29 | 27.673500 |
| 17 | REST_chr6:110299801-110300001_Ref | 2.371066 | 3.059534 | -0.688468 | 24.055690 | 1 | 28.255100 |
| 18 | REST_chr17:40332210-40332410_Ref | 2.371066 | 3.041209 | -0.670142 | 17.722268 | 9 | 26.265300 |
| 19 | REST_chr20:44859682-44859882_Ref | 2.371066 | 2.946699 | -0.575633 | 15.839417 | 13 | 26.265300 |
| 20 | REST_chr6:38197627-38197827_Ref | 2.371066 | 2.913605 | -0.542539 | 8.405550 | 124 | 25.224500 |
| 21 | REST_chr10:125374513-125374713_Ref | 2.371066 | 2.908094 | -0.537028 | 18.241925 | 5 | 32.979600 |
| 22 | REST_chr15:77994923-77995123_Ref | 2.371066 | 2.898792 | -0.527725 | 12.876124 | 39 | 29.489800 |
| 23 | REST_chr1:227461329-227461529_Ref | 2.371066 | 2.873279 | -0.502213 | 11.342384 | 60 | 26.785700 |
| 24 | REST_chr18:34850077-34850277_Ref | 2.371066 | 2.749982 | -0.378916 | 14.489704 | 22 | 28.663300 |
| 25 | REST_chr10:105038674-105038874_Ref | 2.371066 | 2.681340 | -0.310274 | 8.633759 | 118 | 30.408200 |

### K562/En09: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr10:132536000-132536200_Ref | 4.324276 | 5.108129 | -0.783853 | 13.142056 | 126 | 24.040800 |
| 2 | REST_chr11:66189131-66189331_Ref | 4.324276 | 5.002104 | -0.677828 | 26.509512 | 12 | 28.622400 |
| 3 | REST_chr11:61334731-61334931_Ref | 4.324276 | 4.933157 | -0.608881 | 28.533327 | 7 | 30.040800 |
| 4 | REST_chr19:58828919-58829119_Ref | 4.324276 | 4.673066 | -0.348790 | 7.039341 | 245 | 26.816300 |
| 5 | REST_chr1:202662181-202662381_Ref | 4.324276 | 4.476884 | -0.152608 | 33.472127 | 1 | 29.653100 |
| 6 | REST_chr11:77491090-77491290_Ref | 4.324276 | 4.262569 | 0.061707 | 9.760669 | 185 | 26.949000 |
| 7 | REST_chr15:74557475-74557675_Ref | 4.324276 | 4.132256 | 0.192021 | 30.808533 | 3 | 29.326500 |
| 8 | REST_chr5:152655808-152656008_Ref | 4.324276 | 4.086945 | 0.237331 | 17.299560 | 62 | 28.632700 |
| 9 | REST_chr16:7064055-7064255_Ref | 4.324276 | 3.967552 | 0.356724 | 7.648320 | 234 | 27.408200 |
| 10 | REST_chr19:34231803-34232003_Ref | 4.324276 | 3.776173 | 0.548104 | 32.082504 | 2 | 29.632700 |
| 11 | REST_chrX:42406136-42406336_Ref | 4.324276 | 3.750385 | 0.573891 | 15.538117 | 87 | 23.061200 |
| 12 | REST_chr14:82551246-82551446_Ref | 4.324276 | 3.707216 | 0.617060 | 11.437627 | 158 | 28.061200 |
| 13 | REST_chr19:13552784-13552984_Ref | 4.324276 | 3.670237 | 0.654039 | 28.790325 | 6 | 31.989800 |
| 14 | REST_chr1:11610853-11611053_Ref | 4.324276 | 3.591332 | 0.732944 | 11.990091 | 145 | 27.193900 |
| 15 | REST_chr2:104273126-104273326_Ref | 4.324276 | 3.526578 | 0.797698 | 14.123370 | 111 | 24.826500 |
| 16 | REST_chr8:139801372-139801572_Ref | 4.324276 | 3.463019 | 0.861257 | 24.872703 | 17 | 32.153100 |
| 17 | REST_chr8:143464754-143464954_Ref | 4.324276 | 3.444841 | 0.879435 | 27.706692 | 10 | 31.673500 |
| 18 | REST_chr20:36255481-36255681_Ref | 4.324276 | 3.441425 | 0.882851 | 23.062288 | 26 | 31.071400 |
| 19 | REST_chr2:42018761-42018961_Ref | 4.324276 | 3.409370 | 0.914906 | 18.879851 | 48 | 27.571400 |
| 20 | REST_chr19:7627790-7627990_Ref | 4.324276 | 3.404721 | 0.919555 | 24.980254 | 15 | 26.459200 |
| 21 | REST_chr13:57839183-57839383_Ref | 4.324276 | 3.388997 | 0.935280 | 11.531612 | 154 | 22.479600 |
| 22 | REST_chr1:30209536-30209736_Ref | 4.324276 | 3.367061 | 0.957216 | 30.761604 | 4 | 32.030600 |
| 23 | REST_chr6:38197627-38197827_Ref | 4.324276 | 3.299747 | 1.024529 | 17.109955 | 65 | 25.224500 |
| 24 | REST_chr10:94147170-94147370_Ref | 4.324276 | 3.228132 | 1.096145 | 23.071890 | 25 | 22.673500 |
| 25 | REST_chr10:105038674-105038874_Ref | 4.324276 | 3.217469 | 1.106807 | 24.064451 | 21 | 30.408200 |

### K562/En11: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr15:66297091-66297291_Ref | 1.189258 | 5.923197 | -4.733939 | 6.148554 | 5 | 28.479600 |
| 2 | REST_chr5:177008673-177008873_Ref | 1.189258 | 4.342606 | -3.153348 | 4.728408 | 36 | 30.122400 |
| 3 | REST_chr21:18715468-18715668_Ref | 1.189258 | 4.111784 | -2.922526 | 1.861783 | 233 | 24.693900 |
| 4 | REST_chr10:26656835-26657035_Ref | 1.189258 | 3.910211 | -2.720953 | 3.597633 | 82 | 28.591800 |
| 5 | REST_chr22:49604701-49604901_Ref | 1.189258 | 3.880295 | -2.691037 | 4.656169 | 38 | 29.867300 |
| 6 | REST_chr20:10200229-10200429_Ref | 1.189258 | 3.816309 | -2.627051 | 1.593967 | 248 | 25.928600 |
| 7 | REST_chr6:38197627-38197827_Ref | 1.189258 | 3.802876 | -2.613618 | 3.319579 | 106 | 25.224500 |
| 8 | REST_chr8:142970781-142970981_Ref | 1.189258 | 3.730874 | -2.541617 | 2.880499 | 145 | 29.326500 |
| 9 | REST_chr22:39941873-39942073_Ref | 1.189258 | 3.703364 | -2.514106 | 3.948772 | 66 | 30.918400 |
| 10 | REST_chr11:45565484-45565684_Ref | 1.189258 | 3.651001 | -2.461744 | 2.325761 | 198 | 27.795900 |
| 11 | REST_chr1:227461329-227461529_Ref | 1.189258 | 3.643948 | -2.454690 | 4.546150 | 42 | 26.785700 |
| 12 | REST_chr16:52549074-52549274_Ref | 1.189258 | 3.633697 | -2.444439 | 4.594836 | 40 | 23.061200 |
| 13 | REST_chr15:73639153-73639353_Ref | 1.189258 | 3.631169 | -2.441911 | 5.951446 | 6 | 33.653100 |
| 14 | REST_chr17:6172935-6173135_Ref | 1.189258 | 3.615861 | -2.426603 | 5.948770 | 7 | 28.744900 |
| 15 | REST_chr17:37748682-37748882_Ref | 1.189258 | 3.325194 | -2.135936 | 3.239512 | 112 | 28.663300 |
| 16 | REST_chr9:34430841-34431041_Ref | 1.189258 | 3.233678 | -2.044420 | 3.961565 | 65 | 26.234700 |
| 17 | REST_chr16:24189913-24190113_Ref | 1.189258 | 3.204835 | -2.015578 | 4.040997 | 60 | 29.000000 |
| 18 | REST_chr22:48563155-48563355_Ref | 1.189258 | 3.074615 | -1.885358 | 3.551411 | 85 | 29.959200 |
| 19 | REST_chr13:79163449-79163649_Ref | 1.189258 | 3.029811 | -1.840553 | 6.757981 | 2 | 27.346900 |
| 20 | REST_chr2:182542786-182542986_Ref | 1.189258 | 3.018099 | -1.828842 | 3.185575 | 120 | 23.234700 |
| 21 | REST_chr15:77994923-77995123_Ref | 1.189258 | 2.994497 | -1.805239 | 3.358483 | 101 | 29.489800 |
| 22 | REST_chr19:7627790-7627990_Ref | 1.189258 | 2.955316 | -1.766058 | 4.357068 | 50 | 26.459200 |
| 23 | REST_chr20:36255481-36255681_Ref | 1.189258 | 2.935100 | -1.745842 | 3.276553 | 110 | 31.071400 |
| 24 | REST_chr7:30711545-30711745_Ref | 1.189258 | 2.911517 | -1.722259 | 5.014093 | 26 | 27.326500 |
| 25 | REST_chr16:13385900-13386100_Ref | 1.189258 | 2.877421 | -1.688164 | 4.570283 | 41 | 27.561200 |

### K562/En19: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr13:57839183-57839383_Ref | 2.654989 | 6.211797 | -3.556808 | 6.947829 | 188 | 22.479600 |
| 2 | REST_chrX:20589826-20590026_Ref | 2.654989 | 5.685362 | -3.030373 | 5.155358 | 237 | 24.928600 |
| 3 | REST_chr6:78719937-78720137_Ref | 2.654989 | 4.882828 | -2.227839 | 7.469215 | 166 | 22.867300 |
| 4 | REST_chr18:54774438-54774638_Ref | 2.654989 | 4.702108 | -2.047119 | 9.390790 | 106 | 23.928600 |
| 5 | REST_chrY:16350264-16350464_Ref | 2.654989 | 4.568609 | -1.913620 | 4.560525 | 255 | 24.795900 |
| 6 | REST_chr11:66189131-66189331_Ref | 2.654989 | 4.154408 | -1.499418 | 12.627206 | 43 | 28.622400 |
| 7 | REST_chr19:7627790-7627990_Ref | 2.654989 | 4.144064 | -1.489074 | 15.916968 | 12 | 26.459200 |
| 8 | REST_chr20:36255481-36255681_Ref | 2.654989 | 4.064805 | -1.409815 | 11.006873 | 71 | 31.071400 |
| 9 | REST_chr1:93521876-93522076_Ref | 2.654989 | 3.917866 | -1.262877 | 10.844822 | 77 | 25.040800 |
| 10 | REST_chr11:61334731-61334931_Ref | 2.654989 | 3.869693 | -1.214703 | 15.434940 | 19 | 30.040800 |
| 11 | REST_chr1:202662181-202662381_Ref | 2.654989 | 3.674413 | -1.019424 | 16.470983 | 8 | 29.653100 |
| 12 | REST_chr1:39146611-39146811_Ref | 2.654989 | 3.619191 | -0.964201 | 11.355425 | 66 | 24.030600 |
| 13 | REST_chr4:175749996-175750196_Ref | 2.654989 | 3.586487 | -0.931498 | 10.586392 | 82 | 26.816300 |
| 14 | REST_chr19:34231803-34232003_Ref | 2.654989 | 3.565817 | -0.910827 | 18.054607 | 2 | 29.632700 |
| 15 | REST_chr19:58828919-58829119_Ref | 2.654989 | 3.437707 | -0.782718 | 5.751568 | 222 | 26.816300 |
| 16 | REST_chrX:42406136-42406336_Ref | 2.654989 | 3.365710 | -0.710721 | 11.365010 | 64 | 23.061200 |
| 17 | REST_chr2:19529315-19529515_Ref | 2.654989 | 3.353888 | -0.698898 | 10.271832 | 90 | 23.949000 |
| 18 | REST_chr3:66151464-66151664_Ref | 2.654989 | 3.341948 | -0.686958 | 7.033794 | 183 | 27.387800 |
| 19 | REST_chr8:139801372-139801572_Ref | 2.654989 | 3.329202 | -0.674213 | 13.870570 | 33 | 32.153100 |
| 20 | REST_chr19:45017051-45017251_Ref | 2.654989 | 3.290419 | -0.635430 | 7.972595 | 142 | 24.244900 |
| 21 | REST_chr15:66297091-66297291_Ref | 2.654989 | 3.269109 | -0.614119 | 15.031063 | 23 | 28.479600 |
| 22 | REST_chrX:21741381-21741581_Ref | 2.654989 | 3.254655 | -0.599666 | 15.219680 | 22 | 24.642900 |
| 23 | REST_chr18:34850077-34850277_Ref | 2.654989 | 3.190028 | -0.535039 | 14.915838 | 25 | 28.663300 |
| 24 | REST_chr5:152655808-152656008_Ref | 2.654989 | 3.179189 | -0.524200 | 4.790687 | 248 | 28.632700 |
| 25 | REST_chr12:131875074-131875274_Ref | 2.654989 | 3.172312 | -0.517323 | 14.726424 | 27 | 25.469400 |

### SK-N-SH/En19: top 25 by dynamic range

| rank_dynamic_range | element_id | on_activity | dynamic_range | leakiness (= OFF activity, log2) | separation | rank_separation | fimo_score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr11:66189131-66189331_Ref | 2.715021 | 4.869968 | -2.154947 | 14.539142 | 16 | 28.622400 |
| 2 | REST_chr5:152655808-152656008_Ref | 2.715021 | 4.547217 | -1.832196 | 6.530325 | 228 | 28.632700 |
| 3 | REST_chr1:175712205-175712405_Ref | 2.715021 | 4.319199 | -1.604178 | 6.879561 | 214 | 24.622400 |
| 4 | REST_chr4:6548404-6548604_Ref | 2.715021 | 4.065735 | -1.350714 | 16.113792 | 5 | 23.602000 |
| 5 | REST_chrX:20589826-20590026_Ref | 2.715021 | 4.058570 | -1.343549 | 4.267347 | 311 | 24.928600 |
| 6 | REST_chr20:36255481-36255681_Ref | 2.715021 | 3.995671 | -1.280650 | 11.311572 | 65 | 31.071400 |
| 7 | REST_chr1:202662181-202662381_Ref | 2.715021 | 3.960383 | -1.245362 | 17.920564 | 2 | 29.653100 |
| 8 | REST_chr11:61334731-61334931_Ref | 2.715021 | 3.933030 | -1.218009 | 16.145870 | 4 | 30.040800 |
| 9 | REST_chr12:119499115-119499315_Ref | 2.715021 | 3.925840 | -1.210819 | 15.714174 | 7 | 29.653100 |
| 10 | REST_chr19:34231803-34232003_Ref | 2.715021 | 3.864124 | -1.149103 | 19.719220 | 1 | 29.632700 |
| 11 | REST_chr19:13552784-13552984_Ref | 2.715021 | 3.762299 | -1.047277 | 11.664900 | 55 | 31.989800 |
| 12 | REST_chr3:117041816-117042016_Ref | 2.715021 | 3.654788 | -0.939766 | 5.641160 | 269 | 23.979600 |
| 13 | REST_chr3:66151464-66151664_Ref | 2.715021 | 3.613054 | -0.898033 | 7.688899 | 180 | 27.387800 |
| 14 | REST_chr19:7627790-7627990_Ref | 2.715021 | 3.505059 | -0.790038 | 14.707389 | 13 | 26.459200 |
| 15 | REST_chr15:74557475-74557675_Ref | 2.715021 | 3.480763 | -0.765742 | 10.065545 | 100 | 29.326500 |
| 16 | REST_chr7:30711545-30711745_Ref | 2.715021 | 3.316328 | -0.601307 | 11.758140 | 52 | 27.326500 |
| 17 | REST_chr8:31652911-31653111_Ref | 2.715021 | 3.256400 | -0.541378 | 8.421854 | 149 | 24.561200 |
| 18 | REST_chrX:21741381-21741581_Ref | 2.715021 | 3.180287 | -0.465266 | 15.450187 | 9 | 24.642900 |
| 19 | REST_chr6:90605133-90605333_Ref | 2.715021 | 3.163561 | -0.448540 | 11.263379 | 67 | 22.622400 |
| 20 | REST_chr10:94147170-94147370_Ref | 2.715021 | 3.159551 | -0.444530 | 12.904202 | 33 | 22.673500 |
| 21 | REST_chr6:80551394-80551594_Ref | 2.715021 | 3.080833 | -0.365812 | 10.124909 | 99 | 23.295900 |
| 22 | REST_chr7:154106892-154107092_Ref | 2.715021 | 3.079866 | -0.364845 | 10.607566 | 83 | 24.683700 |
| 23 | REST_chr12:131875074-131875274_Ref | 2.715021 | 3.043529 | -0.328508 | 14.699932 | 14 | 25.469400 |
| 24 | REST_chr2:125195481-125195681_Ref | 2.715021 | 3.041582 | -0.326561 | 6.951696 | 209 | 26.602000 |
| 25 | REST_chr10:105038674-105038874_Ref | 2.715021 | 3.040020 | -0.324998 | 9.242187 | 123 | 30.408200 |

## Cross-context candidate selection: weakest measured percentile

Primary analysis uses **scrambled-paired, FIMO ≥20.86** observations only, in HepG2/En19, K562/En09, K562/En11, K562/En19, SK-N-SH/En19. The operating screen and these five contexts are held fixed; no additional contexts are selected to improve a candidate's score.

Within each context, rank percentile = **100 × ascending average-tie dynamic-range rank / measured scrambled-pair count**. Higher is better; the maximum possible is 100, the lowest untied value is 100/n, and ties share their average percentile. Missing pairs are excluded from that context's denominator and remain NA for the element. Percentiles are computed using all measured eligible scrambled pairs in that context before applying the cross-context coverage filter.

| cell_type | enhancer | n_measured_scrambled |
| --- | --- | --- |
| HepG2 | En19 | 1121 |
| K562 | En09 | 1147 |
| K562 | En11 | 825 |
| K562 | En19 | 1121 |
| SK-N-SH | En19 | 1121 |

Of **1,854** above-threshold canonical elements, **1,292** have a designed scrambled reference; **562** fallback elements are outside the primary cross-context population. **1,108 qualify** with measurements in at least four of five contexts; **184 are excluded for coverage**, including elements with no measured pair in these contexts.

| n_contexts_measured | elements |
| --- | --- |
| 0 | 131 |
| 1 | 39 |
| 2 | 1 |
| 3 | 13 |
| 4 | 285 |
| 5 | 823 |

Candidates are ranked primarily by **minimum measured percentile**, then median percentile, number of measured contexts, and element ID. This is a worst-context criterion applied to one metric, not a composite of dynamic range, leakiness and separation. A four-context candidate has an untested fifth context; no worst rank or activity is imputed for it. Counts and missing context names remain visible.

Raw magnitudes are reported separately: **spread = max(dynamic range) − min(dynamic range)** and **SD = sample standard deviation (ddof=1)** over measured contexts, both in log2 units. These describe cross-context variability, not replicate uncertainty. A stable rank does not guarantee a stable effect magnitude.

[Full ranked candidates](gate_cross_context_candidates.csv) · [All eligible elements and coverage exclusions](gate_cross_context_coverage.csv).

### Motif score and robustness

Spearman correlation of minimum percentile with FIMO score: **ρ = 0.578253, n = 1,108** qualified elements. This is a moderate rank association (descriptive |ρ| bands: weak <0.30, moderate 0.30–<0.60, strong ≥0.60). Motif strength only partially tracks robustness. Additional predictive value requires a held-out comparison; this association does not establish independence. Conservation has not been evaluated here; this correlation cannot establish whether conservation adds or duplicates the information.

### Top 25 cross-context candidates

| cross_context_rank | element_id | n_contexts_measured | minimum_rank_percentile | median_rank_percentile | dynamic_range_spread | dynamic_range_sd | fimo_score | maximum leakiness (= OFF, log2) | missing_contexts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr11:122852576-122852776_Ref | 5 | 99.757576 | 99.910794 | 2.444500 | 1.018195 | 30.714300 | 2.366207 |  |
| 2 | REST_chr19:36370786-36370986_Ref | 5 | 97.575758 | 99.553970 | 1.748631 | 0.708004 | 30.714300 | -0.048414 |  |
| 3 | REST_chr3:131753901-131754101_Ref | 5 | 97.454545 | 99.286351 | 1.136122 | 0.450784 | 26.020400 | 2.328048 |  |
| 4 | REST_chr22:45371515-45371715_Ref | 5 | 96.342551 | 99.636364 | 2.185040 | 0.938799 | 30.081600 | 1.107154 |  |
| 5 | REST_chr3:44574417-44574617_Ref | 5 | 96.342551 | 98.126673 | 2.109262 | 0.821507 | 28.479600 | -0.328083 |  |
| 6 | REST_chr22:31198822-31199022_Ref | 4 | 96.338274 | 99.018733 | 2.437653 | 1.008308 | 28.255100 | 4.615916 | K562/En11 |
| 7 | REST_chr6:35772981-35773181_Ref | 4 | 95.727986 | 98.974130 | 2.372889 | 1.012199 | 28.071400 | 5.074711 | K562/En11 |
| 8 | REST_chr12:110174534-110174734_Ref | 5 | 95.393939 | 98.215879 | 1.041889 | 0.494764 | 28.653100 | 0.095491 |  |
| 9 | REST_chr3:10636661-10636861_Ref | 5 | 94.915254 | 96.774194 | 2.162240 | 0.864436 | 24.428600 | 2.366490 |  |
| 10 | REST_chr1:3418759-3418959_Ref | 5 | 94.681779 | 99.643176 | 3.780073 | 1.469229 | 26.153100 | 4.000992 |  |
| 11 | REST_chr22:34810949-34811149_Ref | 5 | 94.420227 | 96.727273 | 1.080575 | 0.407240 | 22.846900 | 1.221757 |  |
| 12 | REST_chr8:41753488-41753688_Ref | 4 | 93.844781 | 96.833185 | 1.104426 | 0.526334 | 31.949000 | 3.791624 | K562/En11 |
| 13 | REST_chr5:16178976-16179176_Ref | 5 | 93.666369 | 97.769848 | 1.678747 | 0.622127 | 30.734700 | 3.526211 |  |
| 14 | REST_chr19:4173112-4173312_Ref | 5 | 93.666369 | 95.902354 | 0.468125 | 0.211950 | 29.142900 | 3.775585 |  |
| 15 | REST_chr16:10989290-10989490_Ref | 5 | 93.666369 | 94.647636 | 1.993973 | 0.800400 | 32.020400 | 1.630863 |  |
| 16 | REST_chr12:132131208-132131408_Ref | 5 | 93.575758 | 95.640802 | 1.276055 | 0.541403 | 27.795900 | 2.562714 |  |
| 17 | REST_chr10:98841488-98841688_Ref | 5 | 93.487957 | 99.197145 | 1.730537 | 0.702477 | 31.326500 | 1.176656 |  |
| 18 | REST_chr20:42876893-42877093_Ref | 5 | 92.848485 | 97.680642 | 1.178201 | 0.494509 | 28.785700 | 2.099616 |  |
| 19 | REST_chr21:47065841-47066041_Ref | 5 | 92.239072 | 96.966994 | 0.995282 | 0.399663 | 28.163300 | 1.340648 |  |
| 20 | REST_chr12:53135253-53135453_Ref | 5 | 91.030303 | 97.056200 | 2.116201 | 0.782855 | 27.091800 | 1.564319 |  |
| 21 | REST_chr11:74925502-74925702_Ref | 5 | 90.544157 | 97.471665 | 2.112444 | 0.986165 | 32.234700 | 2.535588 |  |
| 22 | REST_chr8:135421915-135422115_Ref | 4 | 90.187333 | 92.771042 | 0.681601 | 0.327312 | 28.061200 | 1.685546 | K562/En11 |
| 23 | REST_chr19:17792471-17792671_Ref | 5 | 90.098127 | 94.826048 | 1.999668 | 0.829314 | 32.398000 | 1.766002 |  |
| 24 | REST_chr20:30556302-30556502_Ref | 5 | 88.760036 | 91.393939 | 1.177916 | 0.483947 | 30.602000 | 3.154583 |  |
| 25 | REST_chr7:32467396-32467596_Ref | 5 | 88.727273 | 95.815170 | 1.346639 | 0.520876 | 29.122400 | 2.476145 |  |

### Top candidates: raw dynamic range in every context (log2 units)

| cross_context_rank | element_id | HepG2/En19 | K562/En09 | K562/En11 | K562/En19 | SK-N-SH/En19 |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr11:122852576-122852776_Ref | 5.037577 | 5.043392 | 6.333263 | 7.482077 | 5.946746 |
| 2 | REST_chr19:36370786-36370986_Ref | 4.191032 | 5.939663 | 4.775738 | 5.712140 | 5.068730 |
| 3 | REST_chr3:131753901-131754101_Ref | 4.179598 | 4.357044 | 4.770800 | 5.315720 | 4.900948 |
| 4 | REST_chr22:45371515-45371715_Ref | 4.025216 | 5.058439 | 6.050683 | 5.484045 | 3.865643 |
| 5 | REST_chr3:44574417-44574617_Ref | 4.504067 | 3.807636 | 5.916898 | 4.034726 | 4.436578 |
| 6 | REST_chr22:31198822-31199022_Ref | 4.485121 | 3.609281 | NA | 4.740935 | 6.046934 |
| 7 | REST_chr6:35772981-35773181_Ref | 4.173468 | 3.501396 | NA | 5.874285 | 4.846946 |
| 8 | REST_chr12:110174534-110174734_Ref | 3.920387 | 3.799793 | 4.212034 | 4.834846 | 4.841682 |
| 9 | REST_chr3:10636661-10636861_Ref | 3.306663 | 3.657918 | 5.468903 | 4.666775 | 3.936619 |
| 10 | REST_chr1:3418759-3418959_Ref | 4.457852 | 3.375053 | 7.155126 | 6.177510 | 5.187221 |
| 11 | REST_chr22:34810949-34811149_Ref | 3.928986 | 3.309366 | 4.389941 | 3.899691 | 4.188065 |
| 12 | REST_chr8:41753488-41753688_Ref | 3.414367 | 4.044822 | NA | 4.518793 | 3.454610 |
| 13 | REST_chr5:16178976-16179176_Ref | 3.809942 | 3.983295 | 4.065805 | 5.088138 | 3.409392 |
| 14 | REST_chr19:4173112-4173312_Ref | 3.490981 | 3.537019 | 3.959107 | 3.633029 | 3.894582 |
| 15 | REST_chr16:10989290-10989490_Ref | 3.184683 | 3.377929 | 5.178656 | 3.753974 | 3.478872 |
| 16 | REST_chr12:132131208-132131408_Ref | 3.510209 | 3.497009 | 3.853426 | 4.773063 | 3.565632 |
| 17 | REST_chr10:98841488-98841688_Ref | 5.041634 | 4.583942 | 4.801258 | 5.117672 | 3.387135 |
| 18 | REST_chr20:42876893-42877093_Ref | 3.811982 | 3.735241 | 3.807142 | 4.913442 | 4.221344 |
| 19 | REST_chr21:47065841-47066041_Ref | 3.885487 | 4.219295 | 3.859445 | 4.185235 | 3.224013 |
| 20 | REST_chr12:53135253-53135453_Ref | 3.728785 | 2.998609 | 3.558546 | 5.114810 | 4.034565 |
| 21 | REST_chr11:74925502-74925702_Ref | 3.508459 | 3.769289 | 5.199990 | 5.204790 | 3.092346 |
| 22 | REST_chr8:135421915-135422115_Ref | 3.761472 | 3.147458 | NA | 3.558646 | 3.079871 |
| 23 | REST_chr19:17792471-17792671_Ref | 2.884589 | 3.021321 | 4.884257 | 3.775681 | 4.178883 |
| 24 | REST_chr20:30556302-30556502_Ref | 3.087337 | 4.175083 | 3.621658 | 3.228763 | 2.997167 |
| 25 | REST_chr7:32467396-32467596_Ref | 3.067414 | 3.514120 | 3.386141 | 4.414053 | 3.923094 |

### Top candidates: leakiness = OFF activity in every context (log2 units)

| cross_context_rank | element_id | HepG2/En19 | K562/En09 | K562/En11 | K562/En19 | SK-N-SH/En19 |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | REST_chr11:122852576-122852776_Ref | 0.911684 | 2.366207 | -0.661195 | 0.135300 | 0.797595 |
| 2 | REST_chr19:36370786-36370986_Ref | -1.636051 | -0.048414 | -0.632411 | -0.728285 | -1.027394 |
| 3 | REST_chr3:131753901-131754101_Ref | 1.465306 | 2.328048 | 1.202552 | 0.941318 | 0.823052 |
| 4 | REST_chr22:45371515-45371715_Ref | -0.061992 | 1.107154 | -2.089596 | -0.107857 | 0.318165 |
| 5 | REST_chr3:44574417-44574617_Ref | -1.746142 | -0.328083 | -3.189763 | -1.346219 | -2.201276 |
| 6 | REST_chr22:31198822-31199022_Ref | 0.725449 | 4.615916 | NA | 0.840476 | 0.048854 |
| 7 | REST_chr6:35772981-35773181_Ref | 2.736776 | 5.074711 | NA | 2.490457 | 2.907341 |
| 8 | REST_chr12:110174534-110174734_Ref | -1.142167 | 0.095491 | -1.682854 | -0.929756 | -0.921874 |
| 9 | REST_chr3:10636661-10636861_Ref | 1.248900 | 2.366490 | -0.249163 | 0.852085 | 1.389042 |
| 10 | REST_chr1:3418759-3418959_Ref | 1.082264 | 4.000992 | -0.272592 | 1.518299 | 1.130431 |
| 11 | REST_chr22:34810949-34811149_Ref | -1.292565 | 1.221757 | -1.182277 | -0.329008 | -1.361126 |
| 12 | REST_chr8:41753488-41753688_Ref | 1.263715 | 3.791624 | NA | 1.065361 | 2.085410 |
| 13 | REST_chr5:16178976-16179176_Ref | 0.852779 | 3.526211 | -0.918450 | 0.852209 | 2.141186 |
| 14 | REST_chr19:4173112-4173312_Ref | 0.774853 | 3.775585 | -2.242935 | 1.462107 | 1.435243 |
| 15 | REST_chr16:10989290-10989490_Ref | 0.783654 | 1.630863 | -1.686696 | 1.496169 | 1.186847 |
| 16 | REST_chr12:132131208-132131408_Ref | -0.005185 | 2.562714 | -1.240634 | 0.163532 | 0.600457 |
| 17 | REST_chr10:98841488-98841688_Ref | -1.902316 | 1.176656 | -1.315070 | -1.153906 | -0.649770 |
| 18 | REST_chr20:42876893-42877093_Ref | 0.033714 | 2.099616 | -0.639567 | -0.158165 | -0.066183 |
| 19 | REST_chr21:47065841-47066041_Ref | -0.524273 | 1.340648 | -1.206400 | -0.392153 | 0.170986 |
| 20 | REST_chr12:53135253-53135453_Ref | -0.320317 | 1.564319 | -1.674192 | -0.088983 | 0.318060 |
| 21 | REST_chr11:74925502-74925702_Ref | 0.787362 | 2.535588 | -1.490011 | 0.636100 | 2.224390 |
| 22 | REST_chr8:135421915-135422115_Ref | -0.679942 | 1.685546 | NA | 0.270180 | -0.208850 |
| 23 | REST_chr19:17792471-17792671_Ref | 0.711725 | 1.766002 | -2.134999 | 1.569805 | 0.566723 |
| 24 | REST_chr20:30556302-30556502_Ref | 1.089109 | 3.154583 | -1.108552 | 0.759069 | 1.614843 |
| 25 | REST_chr7:32467396-32467596_Ref | 0.092671 | 2.476145 | -1.197160 | -0.592072 | 0.557298 |

Among the displayed candidates, maximum measured OFF activity ranges from **-0.33 to 5.07** log2 units. Large, consistently ranked dynamic range can coexist with substantial residual OFF activity; leakiness is shown but does not enter the robustness ranking.

### Dynamic range across contexts: top 10 candidates

![Dynamic range across contexts](../figures/gate_cross_context_top10.png)

[Vector PDF](../figures/gate_cross_context_top10.pdf) · [Vector SVG](../figures/gate_cross_context_top10.svg). Each line is one candidate in worst-percentile rank order; missing contexts break the line and have no point. The dashed line marks the existing log2 range screen, not a fitted threshold.

## REST response versus a usable gate

The strongest score–repression correlations occur in En02/En11 contexts, yet the passing screen is concentrated in En19/En09 (with K562/En11 also passing), because En02 has almost no ON state to switch: a context can be highly REST-responsive and still be unusable as a gate under the declared screen.

## Reproduction and boundaries

Run `make gate-metrics PYTHON=.venv/bin/python` with FIMO on PATH. The command is offline. It consumes the existing continuous dataset, validated scores, GEO archive, author results and Table S2. It does not rewrite the analysis dataset, classification results or gate override. It writes the gate-specific source/pair tables, full rankings, context summaries, report and deterministic PNG/PDF/SVG files. Input, output and FIMO hashes are recorded in `data/processed/gate_metrics_manifest.json`. The [two-run receipt](gate_metrics_reproducibility.json) records actual byte comparisons.

The assay is episomal and these are cell lines. Screen-positive sequence pairs are experimental candidates, not demonstrated circuits or verified occupancy switches. NegCtrl fallback measures repression relative to a population baseline, not a sequence-matched perturbation. Keep it distinguishable in any downstream selection. No data artifacts are staged or committed.
