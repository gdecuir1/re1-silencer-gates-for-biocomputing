# Threshold-associated diagnostic enrichment

Derived only from the tested denominators and diagnostic-call counts in [scoring_validation.md](scoring_validation.md#fixed-abovebelow-split-diagnostic-calls-only). This is arithmetic on the saved report, not a new assay analysis or reproduced Figure 2B silencer classification.

The diagnostic is negative activity with supplied padj ≤0.01 in at least one measured enhancer context. The threshold is fixed at 20.86. Enrichment = (calls at or above / tested at or above) / (calls below / tested below). Ratios use the integer counts, not the rounded reported fractions.

| Cell type | Calls below | Tested below | Fraction below (reported) | Calls at or above | Tested at or above | Fraction at or above (reported) | Enrichment (fold) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HepG2 | 433 | 6207 | 0.069760 | 635 | 1736 | 0.365783 | 5.243 |
| SK-N-SH | 435 | 6207 | 0.070082 | 577 | 1736 | 0.332373 | 4.743 |
| K562 | 71 | 6207 | 0.011439 | 138 | 1736 | 0.079493 | 6.949 |
| GM12878 | 197 | 6207 | 0.031738 | 61 | 1736 | 0.035138 | 1.107 |

HepG2 and SK-N-SH show approximately fivefold diagnostic enrichment; K562 is closer to sevenfold. GM12878 has only a small broad-split difference, not literal zero enrichment. The scoring audit finds no clear abrupt step exactly at the threshold. These descriptive ratios neither validate the published binary labels nor measure matched-context continuous repression.
