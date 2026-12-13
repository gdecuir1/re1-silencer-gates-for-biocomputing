# Conservation gain in all cell-line/enhancer contexts

**GM12878: (b) consistent gain is not demonstrated under the existing every-fold rule, although 5/5 comparisons are measurable. Positive mean gains occur in 3/5 measured contexts, but none improves in every fold. The evidence is mixed, not proof of biological absence and not (c) an unmeasurable comparison.**

No cancer effect is identified: with one non-cancer line, cancer status is fully confounded with that line's identity, lineage and experimental conditions.

## Fixed analysis and exclusions

Only the usability-screen restriction is removed. Cohort: canonical FIMO >= 20.86, scrambled references, measured ON and OFF and dynamic range, and completely covered 21-base motif-window phyloP. Missing data are not imputed. The element-level audit records overlapping exclusion reasons. Each context keeps its own complete cases.

`folds.build_folds` and `heldout_validation.evaluate`/`summarize` are imported unchanged. Full 200-base sequences use CD-HIT-EST global identity 0.95, coverage 0.95 on both sequences, both strands, one thread. Whole connected chromosome/cluster components remain in one shared fold. No tuning, feature selection or outcome-driven splits. Training-only empirical ranks feed OLS with an intercept: FIMO alone versus FIMO plus motif-window mean phyloP. Test outcomes enter evaluation only.

At least **30 test elements in each of 5 folds** are required (at least 150 complete elements in total). This is a pragmatic floor to avoid tiny descriptive correlation estimates, not a power calculation or guarantee of stability. An undersized fold suppresses the whole context comparison; constant outcomes/predictions or rank-deficient training designs are unmeasurable. No fold is dropped selectively. A compressed but nonconstant activity distribution is not itself unmeasurable: Spearman concerns ordering, not raw scale.

Shared union: **1152 elements**, **1144 clusters**, largest **3**, **22** connected components. The expanded union is reclustered with the existing machinery; original validation files are preserved. Compared with the original union: 1 new elements; 123/1151 shared elements change fold ID.

| fold | n_elements | n_clusters | chromosomes |
| --- | --- | --- | --- |
| 0 | 235 | 233 | chr10,chr16,chr18,chr4,chr9 |
| 1 | 228 | 226 | chr12,chr20,chr21,chr6,chr8 |
| 2 | 232 | 232 | chr1,chr14,chr3,chrX |
| 3 | 223 | 220 | chr11,chr15,chr2,chr7,chrY |
| 4 | 234 | 233 | chr13,chr17,chr19,chr22,chr5 |

## All 20 comparisons

Gain = augmented minus baseline held-out Spearman (delta rho, unitless), not partial Spearman. Means are unweighted across the five folds. Min/max and SD describe folds, not confidence intervals; training sets overlap. Consistency means positive delta in all five folds, not a formal significance test. No multiplicity-adjusted p-values or causal cancer comparison are claimed.

| cell_type | enhancer | cancer_status | screen_pass | n_elements | baseline_spearman | augmented_spearman | gain | gain_min | gain_max | folds_improved | status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GM12878 | En02 | non-cancer | False | 1041 | 0.065660 | 0.041430 | -0.024230 | -0.059634 | 0.006322 | 2 | measured |
| GM12878 | En09 | non-cancer | False | 1137 | 0.548806 | 0.567697 | 0.018891 | -0.003067 | 0.032414 | 4 | measured |
| GM12878 | En11 | non-cancer | False | 817 | 0.087770 | 0.079485 | -0.008285 | -0.095790 | 0.036165 | 3 | measured |
| GM12878 | En19 | non-cancer | False | 1111 | 0.442696 | 0.462385 | 0.019689 | -0.003222 | 0.043294 | 4 | measured |
| GM12878 | En21 | non-cancer | False | 991 | 0.457853 | 0.481520 | 0.023667 | -0.005570 | 0.050352 | 4 | measured |
| HepG2 | En02 | cancer | False | 1041 | 0.467065 | 0.503184 | 0.036119 | -0.012890 | 0.086340 | 3 | measured |
| HepG2 | En09 | cancer | False | 1137 | 0.636308 | 0.646754 | 0.010446 | -0.003401 | 0.026258 | 3 | measured |
| HepG2 | En11 | cancer | False | 817 | 0.485348 | 0.500078 | 0.014730 | -0.033354 | 0.051947 | 4 | measured |
| HepG2 | En19 | cancer | True | 1111 | 0.588093 | 0.622602 | 0.034509 | 0.020324 | 0.051168 | 5 | measured |
| HepG2 | En21 | cancer | False | 991 | 0.474855 | 0.490605 | 0.015750 | 0.001917 | 0.024782 | 5 | measured |
| K562 | En02 | cancer | False | 1041 | 0.395582 | 0.424304 | 0.028722 | 0.006616 | 0.044235 | 5 | measured |
| K562 | En09 | cancer | True | 1137 | 0.636721 | 0.656235 | 0.019514 | 0.004272 | 0.045104 | 5 | measured |
| K562 | En11 | cancer | True | 817 | 0.499601 | 0.538232 | 0.038631 | -0.007482 | 0.072234 | 4 | measured |
| K562 | En19 | cancer | True | 1111 | 0.553554 | 0.591684 | 0.038130 | 0.001667 | 0.062969 | 5 | measured |
| K562 | En21 | cancer | False | 991 | 0.474801 | 0.494831 | 0.020029 | -0.000731 | 0.049424 | 4 | measured |
| SK-N-SH | En02 | cancer | False | 1041 | 0.459735 | 0.487088 | 0.027352 | 0.003609 | 0.047356 | 5 | measured |
| SK-N-SH | En09 | cancer | False | 1137 | 0.596473 | 0.616656 | 0.020183 | -0.003432 | 0.035596 | 4 | measured |
| SK-N-SH | En11 | cancer | False | 817 | 0.476253 | 0.515475 | 0.039223 | -0.017303 | 0.066041 | 4 | measured |
| SK-N-SH | En19 | cancer | True | 1111 | 0.538053 | 0.579216 | 0.041163 | 0.018321 | 0.060225 | 5 | measured |
| SK-N-SH | En21 | cancer | False | 991 | 0.439628 | 0.461493 | 0.021866 | 0.002924 | 0.035204 | 5 | measured |

[Summary and per-fold values](gain_by_context.csv) · [Long fold table](gain_by_context_folds.csv) · [Complete-case audit](gain_by_context_cases.csv) · [Predictions](gain_by_context_predictions.csv) · [Coefficients](gain_by_context_coefficients.csv) · [Assignments](../folds/gain_by_context_assignments.csv)

## Operating range and interpretation

Gain tracks median range positively across the 20 measured contexts (descriptive Spearman rho = 0.662).

Screen flags and Figure B's range axis retain the original operating-region medians (above-threshold, mixed scrambled/NegCtrl references). The CSV also includes scrambled-only and model-complete-case medians. Neither model includes fallback outcomes. A passing screen requires both median ON >= 1.0 and median range >= 1.0 log2 units; the vertical line alone is not the whole screen.

![Fold ranges](../figures/gain_by_context.png)

Figure A: means and fold min–max, explicitly not confidence intervals. Orange is GM12878; blue shades identify the three cancer lines. Filled markers pass the screen.

![Gain versus range](../figures/gain_vs_range.png)

Figure B: Gain tracks median range positively across the 20 measured contexts (descriptive Spearman rho = 0.662). Contexts share elements and cell/enhancer factors; this is a descriptive association, not an independent-sample test.

These data cannot distinguish technical measurement compression from broader cell-specific biology or establish equivalence when a gain is inconsistent. Positive gain in a screen-failing context does not make that context a usable gate. The cohort and analysis are internal to the same MPRA dataset, not external replication.

## Reproduction

Run `make gain-by-context PYTHON=.venv/bin/python` with `cd-hit-est` on PATH. No conservation is re-extracted. The provenance manifest records input/output hashes and software. [Resource measurements and replay](gain_by_context_run.json). Nothing under data/ is committed.
