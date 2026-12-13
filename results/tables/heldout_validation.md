# Held-out chromosome validation of conservation

**Verdict: Conservation improves held-out prediction in every fold for 4 of 6 outcomes. The other outcomes do not meet the every-fold consistency criterion.**

- dynamic_range, HepG2/En19: **consistent improvement in every fold** (5/5 folds; mean Δρ=+0.035885, range +0.008877 to +0.051168).
- dynamic_range, K562/En09: **consistent improvement in every fold** (5/5 folds; mean Δρ=+0.018248, range +0.009157 to +0.045104).
- dynamic_range, K562/En11: **inconsistent improvement across folds** (4/5 folds; mean Δρ=+0.037236, range -0.009883 to +0.072234).
- dynamic_range, K562/En19: **consistent improvement in every fold** (5/5 folds; mean Δρ=+0.037315, range +0.006599 to +0.062969).
- dynamic_range, SK-N-SH/En19: **consistent improvement in every fold** (5/5 folds; mean Δρ=+0.041421, range +0.012176 to +0.060225).
- minimum_rank_percentile, across_contexts/five_passing_contexts: **inconsistent improvement across folds** (4/5 folds; mean Δρ=+0.036752, range -0.005609 to +0.055982).

## Cohort and fixed folds

Canonical FIMO ≥20.86, scrambled-paired only, in the five specified passing contexts. There are **1,151 distinct elements** in the union of complete cases across the six endpoints. All observations of an element use one shared fold. Each endpoint retains its own available complete cases; no intersection across all contexts is required and no missing outcome is imputed. Both models use exactly the same rows, including fully covered motif-window phyloP. No NegCtrl fallback is included.

| outcome | cell_type | enhancer | n_source | n_complete_cases | n_excluded |
| --- | --- | --- | --- | --- | --- |
| dynamic_range | HepG2 | En19 | 1292 | 1111 | 181 |
| dynamic_range | K562 | En09 | 1292 | 1137 | 155 |
| dynamic_range | K562 | En11 | 1292 | 817 | 475 |
| dynamic_range | K562 | En19 | 1292 | 1111 | 181 |
| dynamic_range | SK-N-SH | En19 | 1292 | 1111 | 181 |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 1108 | 1098 | 10 |

CD-HIT-EST on full 200-bp sequences produced **1,143 clusters**, largest **3 elements**; **7** clusters contain multiple elements. There are **22** connected chromosome/cluster components. Components are greedily balanced by element count with deterministic ties. Chromosomes and clusters are never split across folds; fold IDs are zero-based.

Existing config, unchanged: global sequence identity 0.95, coverage of both sequences 0.95, both strands, one thread, sorted element IDs, CD-HIT accurate greedy mode. Shared clusters link whole chromosomes before assignment. CD-HIT is representative-based; membership is not a guarantee that every distant relative or transposon-family member is grouped.

| fold | n_elements | n_clusters | n_components | chromosomes |
| --- | --- | --- | --- | --- |
| 0 | 235 | 233 | 4 | chr10,chr16,chr18,chr4,chr9 |
| 1 | 227 | 225 | 4 | chr12,chr20,chr21,chr3,chr6 |
| 2 | 232 | 232 | 4 | chr1,chr14,chr8,chrX |
| 3 | 223 | 220 | 5 | chr11,chr15,chr2,chr7,chrY |
| 4 | 234 | 233 | 5 | chr13,chr17,chr19,chr22,chr5 |

[Fold assignments](../folds/heldout_assignments.csv) · [Cluster sizes](../folds/heldout_clusters.csv) · [Provenance](../folds/heldout_manifest.json)

## Two fixed models and rank preprocessing

Baseline: OLS with intercept and ranked FIMO alone. Augmented: OLS with intercept, ranked FIMO and ranked motif-window mean phyloP. The target is ranked within the training fold. No tuning, feature selection, extra models or pooled-enhancer fit.

Ranks use the training empirical mid-distribution: (number of training values less than x + half the number equal to x) / training n. For training observations this equals (average-tie rank − 0.5) / n. Test predictors are mapped with that training distribution alone, with tails at 0 and 1. Spearman compares held-out predictions with observed held-out outcomes. Test outcome ranks enter evaluation only. This extends the in-sample rank-linear framing without letting test observations determine fitting or preprocessing.

Dynamic range is scrambled ON minus intact OFF in log2 units, fit separately per context. Robustness is the existing minimum context rank percentile, one value per element with at least four measured contexts. Its original cohort-wide rank denominators are frozen as part of the target definition; the target is not recomputed or selected using validation scores.

## All held-out folds

Δρ = augmented − baseline held-out Spearman; positive means conservation helps. The expected balanced size is approximate: chromosome constraints and endpoint missingness determine the actual n_test below.

| outcome | cell_type | enhancer | fold | n_train | n_test | baseline_spearman | augmented_spearman | delta | improved |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dynamic_range | HepG2 | En19 | 0 | 885 | 226 | 0.546154 | 0.597322 | 0.051168 | True |
| dynamic_range | HepG2 | En19 | 1 | 891 | 220 | 0.613691 | 0.622568 | 0.008877 | True |
| dynamic_range | HepG2 | En19 | 2 | 888 | 223 | 0.626302 | 0.667413 | 0.041110 | True |
| dynamic_range | HepG2 | En19 | 3 | 895 | 216 | 0.602994 | 0.647934 | 0.044939 | True |
| dynamic_range | HepG2 | En19 | 4 | 885 | 226 | 0.550135 | 0.583467 | 0.033332 | True |
| dynamic_range | K562 | En09 | 0 | 906 | 231 | 0.631197 | 0.648175 | 0.016977 | True |
| dynamic_range | K562 | En09 | 1 | 916 | 221 | 0.679440 | 0.688597 | 0.009157 | True |
| dynamic_range | K562 | En09 | 2 | 905 | 232 | 0.630215 | 0.640415 | 0.010200 | True |
| dynamic_range | K562 | En09 | 3 | 915 | 222 | 0.657557 | 0.667361 | 0.009803 | True |
| dynamic_range | K562 | En09 | 4 | 906 | 231 | 0.588064 | 0.633168 | 0.045104 | True |
| dynamic_range | K562 | En11 | 0 | 647 | 170 | 0.512282 | 0.546302 | 0.034020 | True |
| dynamic_range | K562 | En11 | 1 | 665 | 152 | 0.644831 | 0.634948 | -0.009883 | False |
| dynamic_range | K562 | En11 | 2 | 644 | 173 | 0.484095 | 0.530519 | 0.046425 | True |
| dynamic_range | K562 | En11 | 3 | 667 | 150 | 0.457548 | 0.529782 | 0.072234 | True |
| dynamic_range | K562 | En11 | 4 | 645 | 172 | 0.398892 | 0.442278 | 0.043386 | True |
| dynamic_range | K562 | En19 | 0 | 885 | 226 | 0.529119 | 0.569759 | 0.040640 | True |
| dynamic_range | K562 | En19 | 1 | 891 | 220 | 0.595541 | 0.602140 | 0.006599 | True |
| dynamic_range | K562 | En19 | 2 | 888 | 223 | 0.591364 | 0.622484 | 0.031120 | True |
| dynamic_range | K562 | En19 | 3 | 895 | 216 | 0.604512 | 0.649759 | 0.045247 | True |
| dynamic_range | K562 | En19 | 4 | 885 | 226 | 0.455259 | 0.518227 | 0.062969 | True |
| dynamic_range | SK-N-SH | En19 | 0 | 885 | 226 | 0.491366 | 0.551591 | 0.060225 | True |
| dynamic_range | SK-N-SH | En19 | 1 | 891 | 220 | 0.576506 | 0.588682 | 0.012176 | True |
| dynamic_range | SK-N-SH | En19 | 2 | 888 | 223 | 0.534412 | 0.579938 | 0.045526 | True |
| dynamic_range | SK-N-SH | En19 | 3 | 895 | 216 | 0.584640 | 0.623895 | 0.039255 | True |
| dynamic_range | SK-N-SH | En19 | 4 | 885 | 226 | 0.506475 | 0.556398 | 0.049923 | True |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 0 | 876 | 222 | 0.541318 | 0.585359 | 0.044041 | True |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 1 | 883 | 215 | 0.658526 | 0.652917 | -0.005609 | False |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 2 | 875 | 223 | 0.612232 | 0.645893 | 0.033660 | True |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 3 | 883 | 215 | 0.571743 | 0.627427 | 0.055684 | True |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 4 | 875 | 223 | 0.482149 | 0.538131 | 0.055982 | True |

## Per-fold spread and consistency

Means are unweighted across folds; SD is sample SD across folds. Shared training sets make folds dependent, so these spreads are descriptive, not confidence intervals.

| outcome | cell_type | enhancer | folds_improved | n_folds | verdict |
| --- | --- | --- | --- | --- | --- |
| dynamic_range | HepG2 | En19 | 5 | 5 | consistent improvement in every fold |
| dynamic_range | K562 | En09 | 5 | 5 | consistent improvement in every fold |
| dynamic_range | K562 | En11 | 4 | 5 | inconsistent improvement across folds |
| dynamic_range | K562 | En19 | 5 | 5 | consistent improvement in every fold |
| dynamic_range | SK-N-SH | En19 | 5 | 5 | consistent improvement in every fold |
| minimum_rank_percentile | across_contexts | five_passing_contexts | 4 | 5 | inconsistent improvement across folds |

| outcome | cell_type | enhancer | metric | mean | median | min | max | sd |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dynamic_range | HepG2 | En19 | baseline_spearman | 0.587855 | 0.602994 | 0.546154 | 0.626302 | 0.037204 |
| dynamic_range | HepG2 | En19 | augmented_spearman | 0.623741 | 0.622568 | 0.583467 | 0.667413 | 0.034691 |
| dynamic_range | HepG2 | En19 | delta | 0.035885 | 0.041110 | 0.008877 | 0.051168 | 0.016422 |
| dynamic_range | K562 | En09 | baseline_spearman | 0.637295 | 0.631197 | 0.588064 | 0.679440 | 0.034270 |
| dynamic_range | K562 | En09 | augmented_spearman | 0.655543 | 0.648175 | 0.633168 | 0.688597 | 0.022450 |
| dynamic_range | K562 | En09 | delta | 0.018248 | 0.010200 | 0.009157 | 0.045104 | 0.015343 |
| dynamic_range | K562 | En11 | baseline_spearman | 0.499530 | 0.484095 | 0.398892 | 0.644831 | 0.091384 |
| dynamic_range | K562 | En11 | augmented_spearman | 0.536766 | 0.530519 | 0.442278 | 0.634948 | 0.068459 |
| dynamic_range | K562 | En11 | delta | 0.037236 | 0.043386 | -0.009883 | 0.072234 | 0.029907 |
| dynamic_range | K562 | En19 | baseline_spearman | 0.555159 | 0.591364 | 0.455259 | 0.604512 | 0.063315 |
| dynamic_range | K562 | En19 | augmented_spearman | 0.592474 | 0.602140 | 0.518227 | 0.649759 | 0.050755 |
| dynamic_range | K562 | En19 | delta | 0.037315 | 0.040640 | 0.006599 | 0.062969 | 0.020700 |
| dynamic_range | SK-N-SH | En19 | baseline_spearman | 0.538680 | 0.534412 | 0.491366 | 0.584640 | 0.041343 |
| dynamic_range | SK-N-SH | En19 | augmented_spearman | 0.580101 | 0.579938 | 0.551591 | 0.623895 | 0.029009 |
| dynamic_range | SK-N-SH | En19 | delta | 0.041421 | 0.045526 | 0.012176 | 0.060225 | 0.018046 |
| minimum_rank_percentile | across_contexts | five_passing_contexts | baseline_spearman | 0.573194 | 0.571743 | 0.482149 | 0.658526 | 0.067292 |
| minimum_rank_percentile | across_contexts | five_passing_contexts | augmented_spearman | 0.609945 | 0.627427 | 0.538131 | 0.652917 | 0.047974 |
| minimum_rank_percentile | across_contexts | five_passing_contexts | delta | 0.036752 | 0.044041 | -0.005609 | 0.055982 | 0.025423 |

[All fold scores](heldout_scores.csv) · [Summary](heldout_summary.csv) · [Out-of-fold predictions](heldout_predictions.csv) · [Training coefficients](heldout_coefficients.csv)

## Interpretation and reproducibility

This is internal chromosome-held-out validation of an already observed association. The above-threshold cohort and passing contexts were chosen using the existing dataset before this validation; these results are not an independent external replication. No thresholds or folds were changed in response to model scores. A positive in-sample partial correlation alone does not establish predictive benefit; the fold deltas above are the relevant comparison.

Run `make validate-models PYTHON=.venv/bin/python` with `cd-hit-est` on PATH. Only existing local sequences, conservation and gate outcomes are read; conservation is not re-extracted. The manifest records input and output SHA-256 hashes, clustering parameters and software versions. Fold assignments are stored under `results/folds/` for version control; nothing under `data/` is staged or committed. [Two-run receipt](../folds/heldout_reproducibility.json).
