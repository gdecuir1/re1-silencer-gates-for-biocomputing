# RE1 Silencer Gates

**Comparative genomics and reporter assays for prioritizing RE1 silencers as candidate transcriptional NOT-gate components.**

Gabrielle DeCuir and Vrinda Sehgal · Johns Hopkins Applied Comparative Genomics

## Findings

- **Conservation distinguishes strong from weak RE1 sites:** median motif-window phyloP is **0.88** above the **20.86** motif-score threshold, **−0.06** below it and **0.13** for noMotif elements. [Conservation](results/tables/conservation.md)
- **The outcome and cohort matter:** across all canonical elements, conservation adds essentially no information beyond motif score about NegCtrl-relative repression (**partial Spearman −0.05 to 0.04**). Among above-threshold scrambled pairs, partial correlations are **0.21–0.26** for dynamic range and **0.25** for cross-context robustness. [Endpoint comparison](results/tables/conservation.md#conservation-versus-gate-outcomes--descriptive-preview)
- **Conservation improves held-out prediction:** adding motif-window phyloP to ranked FIMO raises held-out Spearman by **+0.02 to +0.04** across chromosome-grouped folds, positive in **28 of 30** fold-outcome comparisons. Both negative folds are the fold with the highest baseline correlation. [Held-out validation](results/tables/heldout_validation.md)
- **Exact motif scoring:** all **7,005 of 7,005** published canonical-site scores match after correcting the motif offset to **(90, 110)**. [Scoring validation](results/tables/scoring_validation.md)
- **m-value enrichment:** at **20.86**, diagnostic negative-activity calls are enriched **5.24×** in HepG2, **4.74×** in SK-N-SH, **6.95×** in K562 and **1.11×** in GM12878. [Threshold relationship](results/tables/threshold_enrichment.md)
- **Enhancer context changes repression:** the SK-N-SH motif-versus-noMotif gap is **0.74** with En02 and **−0.01** with En21; score–repression correlations span **0.57 to 0.28** across **20** contexts. [Context ranking](results/tables/analysis_dataset.md)
- **Operating regions and candidates:** **5** contexts pass the ON/range screen. **1,108** scrambled-paired candidates qualify for ranking by their weakest measured context percentile; **184** are excluded for insufficient coverage. [Gate metrics](results/tables/gate_metrics.md)
- **Chain-only classification mixes distinct evidence:** the **390** mouse-pilot elements resolve into **20 retention candidates, 18 nonretention candidates, 63 unresolved and 289 human-weak sites**. [Pilot evidence](results/tables/pilot_mouse_evidence.md)
- **The usable screen is enhancer-driven, and the conservation gain is not confined to cancer lines:** enhancer identity explains **87.75%** of ON-activity variation across the 20 contexts against **5.79%** for cell line. Removing the usability screen, all **20** contexts are measurable; GM12878 shows positive mean gains in **3 of 5** enhancers (**+0.019 to +0.024**), none consistent in every fold. [Gain across all contexts](results/tables/gain_by_context.md)

## The question and current state

RE1 is a DNA binding site for the transcriptional repressor REST. This project asks whether sequence conservation adds predictive information about human RE1-mediated repression beyond the REST motif score. The source MPRAduo experiment measures reporter activity with a silencer paired to an enhancer. The engineering goal is a defensible candidate list for experimental testing.

The project now connects sequence-verified human coordinates, validated motif scores, matched reporter states and continuous conservation to chromosome-held-out prediction. Human assembly conversion retained **12,815 of 12,866** native elements. The continuous dataset preserves **267,440** observations at **element × cell type × enhancer** resolution. The mouse classification track is complete and frozen; the main deliverable is a ranked set of silencer–enhancer candidates supported by reporter measurements and a fixed comparison of motif-only versus motif-plus-conservation models. [Human conversion](results/tables/liftover_hg19_to_hg38.md) · [Dataset](results/tables/analysis_dataset.md) · [Held-out validation](results/tables/heldout_validation.md)

The assayed cells are GM12878, HepG2, K562 and SK-N-SH. The dataset contains canonical-site elements (`motif`), REST-peak elements without the canonical motif (`noMotif`), and negative controls (`NegCtrl`). All measured results below come from the linked reports; the [report index](results/README.md) distinguishes current evidence from superseded interpretations.

## Results

### Validated motif scoring and the m-value relationship

Scoring was checked before biological interpretation: **7,005 of 7,005 published canonical-site scores match exactly** after correcting the motif offset to **(90, 110), zero-based inclusive**. The fixed m-value is **20.86**. All **8,436** canonical sites were scored; **1,431** have no published canonical-position hit for direct comparison and were scored with uncensored FIMO rather than assigned zero. [Scoring validation](results/tables/scoring_validation.md)

Above-threshold sites show approximately fivefold enrichment for **diagnostic negative-activity calls** in HepG2 and SK-N-SH, and closer to sevenfold in K562; GM12878 changes little. The diagnostic is negative `log2FoldChange` with supplied `padj ≤ 0.01` in any measured enhancer context.

| Cell type | Diagnostic calls / tested below 20.86 | Fraction below | Diagnostic calls / tested at or above 20.86 | Fraction at or above | Diagnostic enrichment (fold) |
| --- | ---: | ---: | ---: | ---: | ---: |
| HepG2 | 433 / 6,207 | 0.07 | 635 / 1,736 | 0.37 | 5.24 |
| SK-N-SH | 435 / 6,207 | 0.07 | 577 / 1,736 | 0.33 | 4.74 |
| K562 | 71 / 6,207 | 0.01 | 138 / 1,736 | 0.08 | 6.95 |
| GM12878 | 197 / 6,207 | 0.03 | 61 / 1,736 | 0.04 | 1.11 |

Source: the [fixed above/below split](results/tables/scoring_validation.md#fixed-abovebelow-split-diagnostic-calls-only). Enrichment ratios are calculated from those integer counts in [threshold_enrichment.md](results/tables/threshold_enrichment.md). The response rises broadly, with **no clear abrupt step exactly at 20.86**.

Continuous analysis is authorized by the recorded override in `data/processed/scoring_validation/gate.json`; scoring and sign checks remain required. The [scoring report](results/tables/scoring_validation.md) documents the decision.

### Repression depends strongly on enhancer context

**An RE1's effective dynamic range is a property of the silencer–enhancer pair rather than of the silencer alone.** In SK-N-SH, the motif-versus-noMotif median gap is **0.74** against En02 and **−0.01** against En21, in log2 activity units. The gap is `median(noMotif activity) − median(motif activity)`; a positive value means the motif population has lower activity. Averaging enhancers would hide this difference. [Context measurements](results/tables/analysis_dataset.md)

Within canonical elements, Spearman correlation between FIMO score and matched repression ranges from **0.57 to 0.28** across the **20** cell/enhancer combinations. The highest-ranked contexts are:

| Rank | Cell / enhancer | Measured motif elements | NegCtrl baseline | Motif-versus-noMotif gap | Spearman ρ |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | SK-N-SH / En02 | 7,602 | 0.02 | 0.74 | 0.57 |
| 2 | SK-N-SH / En11 | 6,627 | 0.72 | 0.53 | 0.54 |
| 3 | HepG2 / En02 | 7,602 | 0.10 | 0.86 | 0.53 |
| 4 | HepG2 / En11 | 6,627 | 0.65 | 0.76 | 0.51 |
| 5 | K562 / En02 | 7,602 | −0.02 | 0.56 | 0.51 |
| 6 | HepG2 / En19 | 7,763 | 2.37 | 0.44 | 0.51 |
| 7 | K562 / En11 | 6,627 | 1.19 | 0.43 | 0.50 |
| 8 | GM12878 / En09 | 7,890 | 1.89 | 0.18 | 0.48 |

Baseline and gap are in log2 activity units; correlation is unitless. The [complete ranked table](results/tables/analysis_dataset.md#ranked-contexts) includes every context, baseline spread, pair counts and Pearson correlations. GM12878 has a positive continuous score response despite its weak binary diagnostic enrichment; the endpoints answer different questions.

For sequence-response analysis, carry forward the strongest context within each cell: SK-N-SH/En02, HepG2/En02, K562/En02 and GM12878/En09. Also retain En19 separately in every cell for active-enhancer follow-up: En02 is the source study's background-control enhancer and has a near-zero baseline. [Recommendation and baseline evidence](results/tables/analysis_dataset.md#context-recommendation)

### Operating regions and cross-context candidates

A useful reporter pair needs an expressed ON state and a lower OFF state. **ON** is the element's scrambled-motif activity; **OFF** is its intact-motif activity. **Dynamic range = ON − OFF**, in log2 units; **leakiness = OFF activity** on the same scale. Separation divides dynamic range by the root-mean-square published standard error of the two states. The metrics remain separate.

The screen requires median ON **≥1.00** and median dynamic range **≥1.00**, using above-threshold elements. Its context summaries use the recorded scrambled or same-context NegCtrl references; primary candidate rankings use scrambled pairs only. These contexts pass:

| Cell / enhancer | Median ON (log2 activity) | Median dynamic range (log2 units) |
| --- | ---: | ---: |
| HepG2 / En19 | 2.37 | 1.14 |
| K562 / En09 | 4.32 | 1.00 |
| K562 / En11 | 1.19 | 1.44 |
| K562 / En19 | 2.65 | 1.22 |
| SK-N-SH / En19 | 2.72 | 1.34 |

Source: [operating-region screen](results/tables/gate_metrics.md#operating-region-screen). En02 is highly REST-responsive but has almost no ON state to switch; En21 has a high ON state with insufficient repression. Thus score responsiveness alone does not identify a useful operating region. K562/En11 passes as well as En19 and En09 contexts.

Of **1,292** above-threshold elements with a designed scrambled reference, **1,108** have measured pairs in at least **4 of 5** passing contexts; **184** are excluded for coverage. Rank candidates by their **minimum measured dynamic-range percentile**, showing the median percentile, each context's raw range and OFF activity alongside. Motif score correlates with this robustness measure at **Spearman 0.58**. NegCtrl fallback rankings are separate because every fallback element in a context shares the same ON baseline. [Candidate selection and complete ranking](results/tables/gate_metrics.md#cross-context-candidate-selection-weakest-measured-percentile)

### Conservation predicts reporter gate quality among strong RE1 candidates

**Conservation adds predictive information about gate quality among above-threshold RE1 candidates.** Motif-window phyloP separates the score-defined populations:

| Population | Elements with complete motif-window coverage | Median phyloP |
| --- | ---: | ---: |
| Canonical, FIMO ≥20.86 | 1,835 | 0.88 |
| Canonical, FIMO <20.86 | 6,464 | −0.06 |
| noMotif | 4,359 | 0.13 |

Source: [conservation strata](results/tables/conservation.md#score-stratified-motif-window-phylop-distributions). Motif-scale analysis uses per-base phyloP; full-element phastCons is retained as a secondary feature. The corrected sanity gate passed using cached windows, with the original failed checks preserved in the report.

The descriptive results depend on the measured outcome and the population:

| Outcome and cohort | FIMO-adjusted Spearman with motif-window phyloP |
| --- | ---: |
| NegCtrl-relative repression, all canonical elements | −0.05 to 0.04 |
| Scrambled-pair dynamic range, above-threshold canonical elements | 0.21 to 0.26 |
| Minimum context percentile, above-threshold scrambled-pair candidates | 0.25 |
| Scrambled-pair dynamic range, all canonical scores | 0.07 to 0.09 |

Source: [conservation previews](results/tables/conservation.md). Raw and adjusted correlations use the same complete cases. Partial Spearman correlates residual ranks after removing their linear relationship with ranked FIMO.

An element-matched scrambled reference controls the surrounding sequence and measures the effect of disrupting that element's motif. A NegCtrl median supplies a shared cell/enhancer baseline across different sequences. The matched comparison therefore targets motif-dependent switching more directly. Cohort composition matters too: **6,582 of 8,436 canonical elements (78.02%)** score below the m-value, where repression is much less frequent. Including this weak-motif majority dilutes the association seen among strong sites. The claim concerns gate quality within the above-threshold candidate population, not a universal predictor for every canonical motif match. [Score strata and endpoint evidence](results/tables/conservation.md) · [Threshold response](results/tables/threshold_enrichment.md)

### Held-out chromosomes test the added information

The fixed comparison uses **1,151** complete-case elements across the requested endpoints, clustered into **1,143** CD-HIT groups with a largest cluster of **3**. Whole chromosomes and clusters stay together. The **5** folds contain **235, 227, 232, 223 and 234** elements; each endpoint uses its available complete cases. Both models are linear regressions on training-only ranks: FIMO alone, or FIMO plus motif-window phyloP. There is no tuning or feature selection.

| Outcome / context | Mean baseline ρ | Mean augmented ρ | Mean Δρ | Fold Δρ range | Folds improved |
| --- | ---: | ---: | ---: | --- | ---: |
| HepG2 / En19 | 0.59 | 0.62 | +0.04 | +0.01 to +0.05 | 5/5 |
| K562 / En09 | 0.64 | 0.66 | +0.02 | +0.01 to +0.05 | 5/5 |
| K562 / En11 | 0.50 | 0.54 | +0.04 | -0.01 to +0.07 | 4/5 |
| K562 / En19 | 0.56 | 0.59 | +0.04 | +0.01 to +0.06 | 5/5 |
| SK-N-SH / En19 | 0.54 | 0.58 | +0.04 | +0.01 to +0.06 | 5/5 |
| Robustness | 0.57 | 0.61 | +0.04 | -0.01 to +0.06 | 4/5 |

Source: [held-out validation](results/tables/heldout_validation.md), including every fold's scores and sample sizes. Conservation improves dynamic-range prediction in every fold for HepG2/En19, K562/En09, K562/En19 and SK-N-SH/En19. K562/En11 and robustness each improve in **4/5** folds and fail the strict every-fold consistency criterion. Across all six outcomes and five folds, **28 of 30** comparisons are positive; both negatives fall in the fold with the highest baseline correlation for its outcome (0.645 and 0.659, against 0.40–0.61 in the remaining folds), where motif score alone leaves least room to improve. The result supports a modest, consistent predictive gain. Fold assignments and their provenance are versioned in `results/folds/`.

### Cell line, enhancer and the cancer-line question

Every context passing the operating-region screen uses a cancer-derived line, and GM12878, the only
non-cancer line in the panel, never passes. Three analyses separate the possible explanations.

**Enhancer identity, not cell line, governs the ON state.** A balanced two-factor sums-of-squares
decomposition of the 20 context medians attributes ON-activity variation almost entirely to the enhancer.
Dynamic range splits more evenly across all four lines, and becomes enhancer-dominated once GM12878 is removed.

| Response | Lines | Cell-line share | Enhancer share | Interaction + noise |
| --- | --- | ---: | ---: | ---: |
| Median ON | All four | 5.79% | 87.75% | 6.46% |
| Median dynamic range | All four | 32.41% | 31.16% | 36.43% |
| Median dynamic range | Excluding GM12878 | 5.54% | 79.68% | 14.77% |

The design has one observation per cell/enhancer combination, so the interaction model is saturated and the
remainder cannot separate genuine interaction from noise in the medians. No inferential p-values are reported.
Source: `results/tables/variance_shares.csv`.

**GM12878's compression extends to constructs with no intact motif.** Comparing activity distributions per
cell line across the three populations, GM12878's interquartile range is roughly half that of the other lines
in every population, including negative controls that contain no silencer at all.

| Population | GM12878 IQR / median IQR of other three lines |
| --- | ---: |
| NegCtrl | 0.61 |
| Scrambled | 0.59 |
| Canonical motif | 0.53 |

Because the compression is present in constructs that cannot be repressed by REST, GM12878's difference cannot
be attributed to RE1 silencing alone. This does not establish a measurement floor: broader differences in
enhancer activity, cell biology or normalization produce the same signature, and the analysis pools enhancers
within each line. Source: `results/tables/control_distributions.csv`, figure `results/figures/control_distributions.*`.

**The conservation gain is measurable in all 20 contexts.** Dropping the usability screen and running the same
chromosome-grouped folds and rank-linear models everywhere, every context clears the minimum fold size and
returns a gain. GM12878 gives positive mean gains with En09, En19 and En21 (+0.019, +0.020, +0.024, each
improving in 4 of 5 folds) and negative means with En02 and En11. None improves in every fold, so consistent
gain is not demonstrated there, but absence is not demonstrated either.

Gain tracks median dynamic range across the 20 contexts at descriptive Spearman **0.662**, which is the more
parsimonious reading: the gain appears where there is range to measure. With a single non-cancer line, cancer
status stays fully confounded with that line's identity, lineage and experimental conditions, so no cancer
effect is claimed. Source: [gain across all contexts](results/tables/gain_by_context.md), figures
`results/figures/gain_by_context.*` and `results/figures/gain_vs_range.*`.

Expanding the cohort to all contexts reclusters the shared union to 1,152 elements in 1,144 CD-HIT groups and
changes the fold assignment of 123 of the 1,151 original elements. The original held-out validation outputs are
preserved unchanged.

### Chain lifting alone contaminates ortholog classification

The mouse pilot exposes distinct sources of contamination in chain-based present/absent calls:

- The element can lift while its motif region does not: **8** pilot elements have element-only mappings. [Independent motif track](results/tables/pilot_mouse_orthologs.md)
- A returned interval can bridge missing source bases or target insertions through the motif. The evidence audit records **112** disrupted-motif alignments. [Alignment evidence](results/tables/pilot_mouse_evidence.md)
- The human canonical site may already be below the binding-score threshold: **289** pilot elements are human-weak. [Human starting-site scores](results/tables/pilot_mouse_evidence.md)

The evidence-aware partition retains all **390** pilot elements:

| Group | Elements | Interpretation and use |
| --- | ---: | --- |
| Retention candidates | 20 | Strong human and corresponding mouse cores with intact, eligible correspondence; prioritize candidate review. |
| Nonretention candidates | 18 | Strong human core and an eligible corresponding mouse core below threshold; review as a sequence contrast. |
| Unresolved | 63 | Human-strong cases with insufficient motif correspondence or scoring evidence, including disrupted or regional alignments; retain the uncertainty. |
| Human-weak | 289 | Human canonical core below 20.86; retain for activity modeling but exclude from the strong-human retention contrast. |

Source: [corrected pilot comparison](results/tables/pilot_mouse_evidence.md). There are no source-unscorable elements in this reported partition. A naive two-way call would mix missing alignment, gapped correspondence and weak starting motifs into a purported lineage-specific class, inflating evidence for human-specific silencing.

Flank anchoring recovered **9** eligible regions from **157** unmapped elements and found **1** above-threshold motif in whole-region scans (**0** in midpoint scans), so it rescued little. [Flank-rescue report](results/tables/pilot_mouse_rescue.md)

## Dataset and repression sign

**Repression = median NegCtrl activity in the same cell and enhancer − element activity. Positive means stronger repression relative to that matched baseline.** A positive raw `log2FoldChange` can still represent repression. Negative repression means activity above the matched baseline; missing activity remains missing.

The [dataset report](results/tables/analysis_dataset.md#repression-sign-and-example) gives this measured example for `REST_chr10:100059172-100059372_Ref` in HepG2/En11:

```text
matched baseline: 0.65; raw activity: 0.34; repression: +0.30
```

Repression is calculated before rounding; displayed measurements use two decimals, with full precision in the linked reports. The dataset keeps supplied activity and padj, population, verified hg38 coordinates where available, canonical-core FIMO score, the threshold indicator and explicit missingness flags. It asserts source row count and exact element/cell/enhancer key preservation; no context is synthesized and no activity is imputed. Controls and unverified native intervals remain present with missing working coordinates. Scores for noMotif and NegCtrl are missing because a canonical site is not defined, not because they were scored below threshold. [Source accounting and missingness](results/tables/analysis_dataset.md)

## Design decisions and why

| Decision | Reason and evidence |
| --- | --- |
| Resolve hg19, then lift to hg38 with sequence verification | Published coordinates match hg19; complete library oligos are checked against the lifted hg38 reference. Only exact verified intervals enter genomic joins. Original IDs and source coordinates remain traceable; never parse working coordinates from IDs. [Assembly](results/tables/coordinate_assembly.md), [conversion](results/tables/liftover_hg19_to_hg38.md) |
| Lift the motif window independently of the full element | Element mapping can succeed without the motif. Separate tracks expose that failure and retain uncertain cases. [Motif-window report](results/tables/pilot_mouse_orthologs.md) |
| Inspect chain blocks and use flanks for regional anchoring | Bounding intervals conceal internal gaps. Flanks locate candidate syntenic regions; chain blocks resolve base-level motif correspondence. [Evidence audit](results/tables/pilot_mouse_evidence.md), [rescue](results/tables/pilot_mouse_rescue.md) |
| Keep element × cell × enhancer observations and matched controls | Baselines and motif effects differ across contexts. A universal zero or an enhancer average would change the scientific question. [Dataset](results/tables/analysis_dataset.md) |
| Use continuous conservation as the modeling feature | Continuous phyloP values can test added predictive information without turning alignment uncertainty into an evolutionary-age label. The 470-way mammalian tracks have been extracted and joined after correcting the gate: phyloP is primary at motif scale, phastCons is secondary at full-element scale, and the population comparison uses above-threshold canonical sites. The original failed checks remain documented. The frozen classification track remains a documented result, not the target variable. [Conservation checks](results/tables/conservation.md) [Dataset boundary](results/tables/analysis_dataset.md#coordinates-motif-scoring-and-missingness) |

Coordinates use zero-based, half-open BED intervals. The motif offset uses inclusive endpoints and is oriented with the library sequence; it must be converted explicitly when writing BED. LiftOver `minMatch` measures source mapping coverage, not sequence identity or REST binding. [Coordinate and mapping contract](results/tables/pilot_mouse_orthologs.md)

## Pipeline and implementation status

Paths are relative to the repository root. **Complete** means implemented and run for the stated scope. The mouse branch is complete and frozen.

| Stage, in execution order | Status | Module / entry point | Make target | Principal output | Report |
| --- | --- | --- | --- | --- | --- |
| Source discovery and schema inspection | Complete; inventory retained | Recorded inspection; source readers in `src/assembly_check.py` | None | Cached GEO tables and schema inventory | [Discovery inventory; state superseded](results/tables/week1_discovery.md) |
| Resolve source assembly | Complete | `src/assembly_check.py` | `assembly-check` | `results/tables/coordinate_assembly_comparisons.csv` | [Assembly](results/tables/coordinate_assembly.md) |
| hg19 → hg38 and sequence verification | Complete | `src/lift.py` | `lift` | `data/processed/elements_hg38.csv` | [Human conversion](results/tables/liftover_hg19_to_hg38.md) |
| Select canonical chr8 pilot and verify references | Complete; frozen pilot scope | `src/pilot.py` | `pilot` | `data/processed/pilot_chr8.bed` | [Pilot setup](results/tables/pilot_setup.md) |
| Element lift to mm39 and mapping sweep | Complete; frozen | `src/pilot_mouse.py` | `pilot-mouse` | `data/processed/pilot_mouse/final/lifted.mm39.bed` | [Mouse lift](results/tables/pilot_mouse_lift.md) |
| Independent motif-window lift and three-way mapping calls | Complete; frozen | `src/pilot_orthologs.py` | `pilot-orthologs` | `data/processed/pilot_mouse/orthologs.mm39.csv` | [Motif coverage](results/tables/pilot_mouse_orthologs.md) |
| Oriented mouse sequence extraction | Complete; frozen | `src/pilot_orthologs.py` | `pilot-orthologs` | `data/processed/pilot_mouse/orthologs.mm39.fa` | [Extraction](results/tables/pilot_mouse_orthologs.md) |
| Mouse FIMO and raw threshold calls | Complete; frozen | `src/pilot_fimo.py`, `src/motifs.py` | `pilot-fimo` | `data/processed/pilot_mouse/fimo_scores.csv` | [Raw FIMO](results/tables/pilot_mouse_fimo.md) |
| Flank-anchored regional rescue | Complete; frozen pilot result | `src/rescue.py` | `pilot-rescue` | `data/processed/pilot_mouse_rescue/rescue.resolved.csv` | [Regional evidence](results/tables/pilot_mouse_rescue.md) |
| Human strength, chain correspondence and comparison eligibility | Complete; frozen | `src/pilot_evidence.py`, `src/alignment_evidence.py`, `src/classify.py` | `pilot-validate` | `data/processed/pilot_mouse_evidence/calls.csv` | [Final pilot comparison](results/tables/pilot_mouse_evidence.md) |
| Full canonical scoring and activity/sign audit | Complete; continuous override recorded | `src/scoring_validation.py` | `scoring-validation` | `data/processed/scoring_validation/canonical_scores.csv`, `gate.json` | [Validation and limitation](results/tables/scoring_validation.md) |
| Context-matched continuous dataset | Complete | `src/dataset.py` | `dataset` | `data/processed/analysis_dataset.csv`, `analysis_dataset_contexts.csv` | [Dataset and context ranking](results/tables/analysis_dataset.md) |
| Reporter operating regions and cross-context rankings | Complete | `src/metrics.py`, `src/gate_metrics.py`, `src/cross_context.py` | `gate-metrics` | `results/tables/gate_metrics_rankings.csv`, `gate_cross_context_candidates.csv` | [Gate metrics](results/tables/gate_metrics.md) |
| Conservation extraction, corrected gate, join and endpoint previews | Complete; offline replay uses cached windows | `src/conservation.py`, `src/conservation_io.py`, `src/conservation_pipeline.py`, `src/conservation_gate_preview.py` | `conservation` | `data/processed/conservation_features.csv`, `analysis_dataset_conservation.csv` | [Conservation](results/tables/conservation.md) |
| Chromosome/CD-HIT grouped folds | Complete; assignments committed | `src/folds.py`, `src/heldout_validation.py` | `validate-models` | `results/folds/heldout_assignments.csv` | [Fold construction](results/tables/heldout_validation.md) |
| FIMO-only and FIMO-plus-phyloP rank-linear models | Complete; no tuning | `src/heldout_validation.py` | `validate-models` | `results/tables/heldout_scores.csv`, `heldout_predictions.csv` | [Held-out results](results/tables/heldout_validation.md) |
| Cell-line versus enhancer variance split | Complete | `src/variance_split.py` | `variance-split` | `results/tables/variance_shares.csv` | README, this page |
| Per-line control and scrambled activity distributions | Complete | `src/control_distributions.py` | `control-distributions` | `results/tables/control_distributions.csv`, `results/figures/control_distributions.*` | README, this page |
| Conservation gain in all 20 contexts, screen removed | Complete; no tuning | `src/conservation_gain_by_context.py` | `gain-by-context` | `results/tables/gain_by_context.csv`, `results/figures/gain_by_context.*`, `gain_vs_range.*` | [Gain across all contexts](results/tables/gain_by_context.md) |
| Additional species: rheMac10, canFam6, bosTau9, monDom5 | Scoped out; not run | Shared `src/orthologs.py`, `src/rescue.py`; mouse orchestration remains specific | None | No validated expanded comparison | None |
| Cofactor ChIP-seq features | Scoped out; not built | No production feature module | None | None | None |
| Cofactor and gapped-k-mer models | Scoped out; explicit scaffolds | `src/model_scaffold.py` | None | No fitted models | None |
| Variant robustness | Scoped out; explicit stub | `src/metrics.py::variant_robustness` | None | No variant analysis | None |

`pilot-validate` rebuilds pilot selection, element lifting, motif lifting and extraction, then runs mouse scoring, rescue and evidence publication in order. Human conversion is an explicit prerequisite, not silently rerun. The continuous dataset consumes validated scores and activities independently of mouse mapping eligibility. `classify.py` supplies conservative state mechanics.

The legacy `src/mpra_schema.py` helper and the model scaffold retain their original element/cell contracts. The production dataset and held-out validation preserve enhancer context and missingness. `src/models.py` remains a compatibility import for `src/model_scaffold.py`; the fitted rank-linear comparison lives in `src/heldout_validation.py`.

## Candidate priorities

Use the scrambled-pair cross-context ranking to select candidates with strong minimum percentiles, then inspect raw dynamic ranges, OFF levels and missing contexts. Conservation adds evidence within this strong-motif population. Keep the frozen mouse retention, nonretention and unresolved groups as a separate sequence-comparison resource. [Candidate list](results/tables/gate_metrics.md) · [Held-out evidence](results/tables/heldout_validation.md) · [Pilot groups](results/tables/pilot_mouse_evidence.md)

## Future work and scope decisions

- **Additional species:** rheMac10, canFam6, bosTau9 and monDom5 were scoped out to focus on continuous mammalian conservation and the human reporter endpoint. Each expansion would require its own correspondence and sequence-verification audit.
- **Cofactor ChIP-seq features:** scoped out because cell-matched occupancy sources and feature definitions need validation before they can support interpretation.
- **Cofactor and gapped-k-mer models:** scoped out to keep the comparison focused on conservation's added information. The fitted models use only motif score and phyloP; richer models would introduce feature selection or tuning and require a nested evaluation design.
- **Variant robustness:** scoped out because variant-to-element correspondence and the intended perturbation endpoint need validation. Cross-context consistency addresses a different question.

## Reproducing and checking the work

Create the declared environment and run software checks from the repository root:

```bash
conda env create -f environment.yml
conda activate re1-gates
make test
make lint
```

With cached inputs and executables available, the analysis commands are:

```bash
make assembly-check
make lift
make pilot-validate
make scoring-validation
make dataset
make gate-metrics
make conservation
make validate-models
make variance-split
make control-distributions
make gain-by-context
```

Use `make TARGET PYTHON=/path/to/python` to select an interpreter. Reference acquisition is explicit and separate: `src/fetch_lift_inputs.py` fetches human conversion inputs, `src/fetch_mouse_scoring_inputs.py` fetches mouse scoring inputs, and `scripts/fetch_genomes.sh` manages manual genome downloads. See the [data catalog](data/README.md) for source locations and provenance. The scoring audit also requires its cached author result tables and score evidence; the analysis targets do not fetch missing inputs.

Software tests cover coordinate contracts, wrappers, mapping uncertainty, score handling, context-specific baselines, missingness, source-key preservation and fold mechanics. External-tool integration tests use synthetic fixtures and can skip when executables are unavailable; a skip is not successful tool verification. Tests of stubs establish explicit failure behavior, not completed models.

The [dataset replay receipt](results/tables/analysis_dataset_reproducibility.json) records byte-identical outputs from paired full builds. The [report index](results/README.md) also links the conversion and pilot replay receipts and describes their scope. These are recorded comparisons with their own inputs and implementations, not guarantees across software versions. Source hashes in manifests can change after documentation or module organization edits; recorded biological outputs must not be presented as a fresh pipeline run.

## Repository organization

| Location | Responsibility |
| --- | --- |
| `src/` | Importable analysis, validation, acquisition helpers and pipeline entry points; explicit stubs are documented as such. |
| `scripts/` | Operational shell commands and standalone rendering of saved results; scientific validation belongs in `src/`. |
| `tests/` | Unit contracts and external-tool integration fixtures. |
| `references/` | Published sequence/score fixtures and provenance. |
| `data/raw/`, `data/processed/` | Local source data, verified sequences and derived observation/evidence tables; do not commit artifacts. |
| `results/tables/` | Reported measurements, limitations and reproducibility receipts. |
| `results/figures/` | Saved operating-region, cross-context candidate, conservation, scoring and mapping figures. |
| `results/folds/` | Versioned chromosome/cluster assignments, provenance and reproducibility receipt. |
| `results/README.md` | Current versus superseded report index and organization decisions. |

Generated data and most results are ignored by Git. The root README is self-contained for the measured findings; linked local artifacts require the documented caches or reproduction commands in a fresh checkout. The research-design companion is background, not the authority for implementation status.

## Limitations

- **Published binary labels remain unreproduced and unused.** Exact motif scores and identical GEO activities support continuous analysis; they do not repair the missing matched-enhancer Figure 2B labels. Supplied padj is not interpreted as that silencer FDR.
- **MPRA is episomal.** Reporter effects do not establish behavior in chromosomal integration, endogenous chromatin or coupled circuits.
- **These are cell lines, not mature neurons.** SK-N-SH does not establish behavior in neurons, organoids or neural computing systems.
- **The output is candidate evidence, not demonstrated gates.** Dynamic range, OFF activity and cross-context consistency are derived from reporter measurements; switching behavior in a coupled circuit remains untested.
- **The operating screen is an engineering choice.** ON/range cutoffs are not experimentally calibrated circuit requirements. Separation uses published standard errors, not replicate spread; no REST occupancy was measured. Scrambled constructs can alter an adjacent base as well as the scored core. Stable cross-context rank does not imply stable magnitude or a low OFF state.
- **Alignment uncertainty is not biological absence.** A disrupted motif or failed chain projection needs its own interpretation; the ancestral state is not identified by the mouse comparison.
- **Generalization has a defined scope.** Chromosome-held-out validation is internal to this dataset. The cohort and passing contexts were selected after inspecting the data; this is not an independent external replication. The mouse pilot does not validate additional species.
- **Conservation is observational.** Its predictive gain does not establish that evolutionary retention causes repression. The comparison changes both reference type and score cohort, so it does not isolate their separate contributions. The m-value defines a score stratum, not a verified binary functional label: some weak sites repress and some strong sites do not. "Functional RE1" here refers to the strong-site candidate population, not demonstrated function for every sequence.

## Sources and attribution

The assay and library sequences come from Mouri et al., *Whole-genome functional characterization of RE1 silencers using a modified massively parallel reporter assay*, with processed activities from GEO and supplementary author tables. UCSC supplies references and chains; JASPAR supplies the REST motif used by FIMO. Local reports document the actual inputs, validations and limitations.

[Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903721/) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196171) · [Author analysis](https://github.com/tewhey-lab/duoREST) · [UCSC](https://hgdownload.soe.ucsc.edu/downloads.html) · [JASPAR](https://jaspar.elixir.no/)