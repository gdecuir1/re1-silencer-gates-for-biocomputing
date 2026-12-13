# Talk source inventory

## Scope and readiness

Inventory for the fixed ten-slide talk. This is a file-reading audit: no assay analysis, model evaluation, tests, pipeline execution, figure generation or commits were performed. This report is the only file written. Read-only commands inspected Git's HEAD tree, filenames, source code, Markdown reports, SVG text/metadata and saved artifact hashes. No external sources were opened or independently verified.

**Available locally:** five figure families in PNG/PDF/SVG, source tables, a full held-out report and the README narrative. **Main presentation gap:** no existing figure compares held-out baseline and augmented predictions. **Main reproducibility gap:** the scientific tables and figures are not committed. **Main wording risk:** the README's rounded mean gains must not be described as the range of individual-fold gains.

“Current authority” below follows [results/README.md](../README.md). “Committed” means present in `git ls-tree -r --name-only HEAD`, not merely present on disk. HEAD contains only `.gitkeep` in `results/tables/` and `results/figures/`; it contains the fold assignments, cluster/count tables, manifest and replay receipt in `results/folds/`. Under `data/`, HEAD contains documentation/placeholders, not measurement files. The committed root README contains rounded summary tables, which are distinguished below from committed underlying result tables.

## 1. Figure inventory

All filenames in `results/figures/` are listed below. Each of the three files in a family shares the stated plot/source/slide assignment. The generators build some plots from an in-memory table that they also save; the corresponding CSV is identified without claiming the plotting function reloads it.

| Every filename | Available formats | Verified content and source files | Generator | Candidate slide(s) and content warning |
| --- | --- | --- | --- | --- |
| `conservation_strata.png`; `conservation_strata.pdf`; `conservation_strata.svg` | PNG, PDF, SVG | Left: density histograms of mean motif-window phyloP for above-threshold canonical, below-threshold canonical and noMotif elements, plus a pooled canonical outline. Right: empirical cumulative distributions for the three strata. Complete motif windows only; shared 0.25-wide histogram bins. Saved source: `results/tables/conservation_stratum_values.csv`; upstream `data/processed/conservation_features.csv`. | `src/conservation_strata.py:118–182`; `src/conservation_pipeline.py:557,601` associates the plotted frame with its saved CSV. | **6**, also **8** as retained evidence. Name matches content. This is neither a fitted bimodal mixture nor a plot of held-out predictive gain. Stored SVG legend records n=1,835, n=6,464 and n=4,359. |
| `gate_operating_region.png`; `gate_operating_region.pdf`; `gate_operating_region.svg` | PNG, PDF, SVG | One point per cell/enhancer with finite medians: median ON activity versus median pairwise ON−OFF, above-threshold canonical elements only. Color identifies cell, marker enhancer; threshold lines and shaded usable region. **Includes the recorded scrambled and NegCtrl fallback references** in the headline medians. Source frame saved as `results/tables/gate_operating_regions.csv`; upstream `data/processed/gate_metrics.csv`. | `src/gate_metrics.py:424–534`; source-frame construction/publication at `operating_regions` and `main` (lines 870 onward). | **5** for the screening rule; **6** for its result. Name matches. It is not a scrambled-only plot and does not establish circuit behavior. Stored text names HepG2/En19, K562/En09, K562/En11, K562/En19 and SK-N-SH/En19. |
| `gate_cross_context_top10.png`; `gate_cross_context_top10.pdf`; `gate_cross_context_top10.svg` | PNG, PDF, SVG | Raw scrambled ON−intact OFF dynamic range across the five fixed contexts, one line per top candidate. Candidates are selected by minimum within-context percentile and coverage; the y-axis is **raw log2 range**, not percentile. NaN values break lines. Source frame saved as `results/tables/gate_cross_context_candidates.csv`; upstream `data/processed/gate_metrics.csv`. | `src/cross_context.py:266–319`; `src/gate_metrics.py:884–946` builds, saves and plots the candidate frame. | **6**, **8**. Name matches. These are observed candidate measurements, not out-of-fold predictions, variant robustness or a baseline comparison. |
| `pilot_mouse_mapping_fimo_flow.png`; `pilot_mouse_mapping_fimo_flow.pdf`; `pilot_mouse_mapping_fimo_flow.svg` | PNG, PDF, SVG | Flow from the chr8 pilot into joint mapping states and then best mouse-window FIMO calls among mapped elements. Direct inputs: `data/processed/pilot_mouse/orthologs.mm39.csv`, `data/processed/pilot_mouse/fimo_scores.csv`. Stored SVG labels: n=390; mapped 219 (56.2%); neither track mapped 157 (40.3%); undetermined 14 (3.6%); motif present 30 (13.7%); below threshold 189 (86.3%). The two percentage stages have different denominators. | `scripts/plot_pilot_mouse_flow.py:51–165`. | **4**, optionally **8**. Filename matches raw mapping/FIMO content. **Not the final 20/18/63/289 comparison partition** and not the older 217/158/15 flow. “Motif present” means a thresholded best window hit, not verified corresponding-site retention. |
| `scoring_validation.png`; `scoring_validation.pdf`; `scoring_validation.svg` | PNG, PDF, SVG | Four cell panels: fraction with negative activity and supplied padj ≤0.01, versus canonical FIMO score in bins of width 1.0. A call can occur in any measured enhancer context. Point area varies with tested n; shading is descriptive 95% Wilson intervals; vertical line at 20.86; below/above summaries are annotated. Saved sources: `data/processed/scoring_validation/bins.csv`, `threshold_split.csv`; upstream `element_audit.csv`. | `src/scoring_validation.py:121–188`; `aggregate` at lines 40 onward and saved-frame publication at lines 385–423. | **2** as empirical motivation, **4** as a validation diagnostic, **6** for diagnostic enrichment. **Filename is broader than the content:** it does not show exact score agreement, reproduce published silencer labels or plot matched-pair gate performance. The figure itself labels the binary endpoint diagnostic and unreproduced. |
| `.gitkeep` | None | Empty directory placeholder; no plot or source data. | No generator. | No slide. |

The local gate, conservation and scoring manifests contain matching SHA-256 values for all three formats of their respective figures. This checks identity with the saved artifacts, not a fresh scientific run. For the mouse flow, SVG labels were read and agree with the current mapping/FIMO reports; a corresponding saved figure hash receipt was **UNVERIFIED**. Pixel-level equivalence across its PNG/PDF/SVG formats was not inspected.

### Slide coverage from existing figure content

| Slide | Existing content candidate | Gap/status |
| --- | --- | --- |
| 1. Title | None | **NO candidate figure.** Title, authors and affiliation text exist in the root README. |
| 2. Intro: the big idea | `scoring_validation` as empirical motivation | No conceptual RE1/REST or NOT-gate schematic exists in this figure directory; the available curve is diagnostic evidence, not an explanatory schematic. |
| 3. Data: what data | None | **NO candidate figure describing the library, assay design or data inventory.** Those facts are in reports. |
| 4. Methods 1: what we tried | Mouse flow; scoring diagnostic | Content exists, but the mouse flow belongs to the frozen classification branch. |
| 5. Methods 2: the key idea | Operating-region plane | Illustrates the ON/range rule; no matched intact/scrambled construct diagram or rank-model/fold diagram exists here. |
| 6. Results 1: what we saw | Conservation strata; operating region; candidate lines; scoring diagnostic | Several existing candidates, with different populations and endpoints. |
| 7. Results 2: comparison with baseline | None | **NO candidate figure showing the two-model held-out comparison.** The descriptive and candidate plots are not substitutes. |
| 8. Discussion | Candidate lines, conservation strata or mouse flow, reused within their stated scope | No independent next-steps graphic; the README supplies scope decisions. |
| 9. Acknowledgements | None | **NO candidate figure.** Source attribution text exists. |
| 10. Thank you | None | **NO candidate figure.** A closing/contact asset is unverified. |

Thus slides **1, 3, 7, 9 and 10** have no content-matched figure candidate under this inventory. This assignment identifies reuse possibilities, not a proposed figure-generation plan.

## 2. Authoritative numbers and claims per slide

Values below are copied at the precision recorded in the named Markdown source; none are newly rounded or recomputed. Each slide has at most six candidate numeric items. These are an inventory, not a requirement to put all items on a slide. Dataset populations, diagnostic calls, paired reporter effects and held-out predictions must remain distinct.

### Slide 2 — Intro: the big idea

Available claim: the README asks whether conservation adds predictive information beyond REST motif score, with reporter-supported silencer–enhancer candidates as the engineering output.

| Candidate number | Exact recorded value | Source / scope |
| --- | --- | --- |
| Fixed m-value | `20.86` | [scoring_validation.md](scoring_validation.md), Expected versus observed; fixed, not fitted here. |
| HepG2 enrichment | `5.243` | [threshold_enrichment.md](threshold_enrichment.md), Enrichment (fold). |
| SK-N-SH enrichment | `4.743` | Same table. |
| K562 enrichment | `6.949` | Same table. |
| GM12878 enrichment | `1.107` | Same table. |

These enrichments concern negative-activity/padj diagnostic calls, not reproduced published silencer labels or gate performance.

### Slide 3 — Data: what data

Available claim: Mouri MPRAduo/GEO activities, canonical and noMotif native sequences, controls, and continuous conservation; grain is element × cell × enhancer. Named cell types are GM12878, HepG2, K562 and SK-N-SH. [README](../../README.md), The question and current state / Sources and attribution.

| Candidate number | Exact recorded value | Source / scope |
| --- | --- | --- |
| Canonical elements | `8436` | [analysis_dataset.md](analysis_dataset.md), Source accounting, motif elements. |
| noMotif elements | `4430` | Same table. |
| NegCtrl elements | `506` | Same table. |
| Continuous observations | `267,440` | Same report, row-count assertion; includes missing activities as rows. |
| Verified hg38 native elements | `12,815` | [liftover_hg19_to_hg38.md](liftover_hg19_to_hg38.md), headline. |
| Designed scrambled partners | `5,866/8,436 (69.54%)` | [gate_metrics.md](gate_metrics.md), Scrambled coverage and pairing; one recorded coverage statistic, not all measured pairs. |

### Slide 4 — Methods 1: what we tried

Available narrative: validate motif scoring and test interval-based cross-species classification; raw alignment/scanning states are insufficient for retention or loss. The frozen classification result is evidence for that methodological lesson, not the evolutionary variable in the held-out models.

| Candidate number | Exact recorded value | Source / scope |
| --- | --- | --- |
| Published score agreement | `7,005/7,005` | [scoring_validation.md](scoring_validation.md), Expected versus observed. |
| Maximum absolute score difference | `0` | Same paragraph. |
| Element lift without motif lift | `8` | [pilot_mouse_orthologs.md](pilot_mouse_orthologs.md), element_only_motif_unmapped. |
| Disrupted motif alignments | `112` | [pilot_mouse_evidence.md](pilot_mouse_evidence.md), Alignment evidence. |
| Accepted rescue anchor pairs | `9` | [pilot_mouse_rescue.md](pilot_mouse_rescue.md), selected flank result. |
| Whole-region above-threshold rescue hits | `1` | Same report, Regional results; this is regional evidence, not proven original-site retention. |

### Slide 5 — Methods 2: the key idea

Available narrative: preserve enhancer context; compare intact activity with its own scrambled construct; screen for an expressed ON state and a lower OFF state; then compare rank-linear FIMO-only and FIMO-plus-phyloP models using whole chromosome/cluster folds. The model definition is in [heldout_validation.md](heldout_validation.md), Two fixed models and rank preprocessing.

| Candidate number | Exact recorded value | Source / scope |
| --- | --- | --- |
| SK-N-SH/En02 motif-versus-noMotif gap | `0.736512` | [analysis_dataset.md](analysis_dataset.md), Ranked contexts; log2 units. |
| SK-N-SH/En21 same gap | `-0.013649` | Same table; supports keeping enhancers separate. |
| Screen minimum median ON | `1.00` | [gate_metrics.md](gate_metrics.md), Operating-region screen; log2 activity. |
| Screen minimum median dynamic range | `1.00` | Same paragraph; log2 difference. |
| Fold cohort | `1,151` | [heldout_validation.md](heldout_validation.md), union of complete cases across endpoints. |
| CD-HIT clusters | `1,143` | Same report, Cohort and fixed folds. |

### Slide 6 — Results 1: what we saw

| Candidate number | Exact recorded value | Source / scope |
| --- | --- | --- |
| Above-threshold median motif phyloP | `0.881952` | [conservation.md](conservation.md), Score-stratified motif-window distributions, complete windows. |
| Below-threshold median motif phyloP | `-0.061500` | Same table. |
| noMotif median at the same window | `0.131714` | Same table. |
| HepG2/En19 dynamic-range partial Spearman | `0.261497` | Same report, Primary per-context dynamic range; above-threshold scrambled pairs. |
| K562/En09 dynamic-range partial Spearman | `0.206101` | Same table. |
| Robustness partial Spearman | `0.252124` | Same report, Cross-context minimum rank percentile; one observation per qualifying element. |

These are descriptive conservation associations, not the held-out improvement numbers.

### Slide 7 — Results 2: comparison with baseline

All six candidate numbers are **mean per-fold ΔSpearman = augmented minus baseline**, copied from [heldout_validation.md](heldout_validation.md), its opening outcome verdicts and Per-fold spread table. They are not individual-fold ranges, effect sizes in log2 activity, or independent replications.

| Outcome | Exact recorded mean Δρ |
| --- | --- |
| HepG2/En19 dynamic range | `+0.035885` |
| K562/En09 dynamic range | `+0.018248` |
| K562/En11 dynamic range | `+0.037236` |
| K562/En19 dynamic range | `+0.037315` |
| SK-N-SH/En19 dynamic range | `+0.041421` |
| Cross-context minimum percentile | `+0.036752` |

The same source records each model's fold scores, ranges, sample sizes and consistency verdicts. The bounded headline and its negative-fold evidence are quoted in Part 3; a mean-only claim would omit that evidence.

### Slide 8 — Discussion: what we learned, next steps

Available interpretation: the population and reference definition matter; candidate robustness, raw magnitude and OFF activity remain distinct. The README deliberately scopes out additional species, cofactor occupancy features, cofactor/gapped-k-mer models and variant robustness, with reasons under Future work and scope decisions.

| Candidate number | Exact recorded value | Source / scope |
| --- | --- | --- |
| Below-threshold canonical fraction | `78.02%` | [conservation.md](conservation.md), measured source inventory; not the mouse-pilot fraction. |
| NegCtrl-repression partial Spearman, SK-N-SH/En19 | `-0.052010` | Same report, Descriptive preview; all canonical scores. |
| NegCtrl-repression partial Spearman, K562/En11 | `0.039559` | Same table. |
| Cross-context candidates qualified | `1,108` | [gate_metrics.md](gate_metrics.md), Cross-context candidate selection. |
| Designed scrambled candidates excluded for coverage | `184` | Same paragraph. |
| FIMO versus minimum-percentile correlation | `0.578253` | Same report, Motif score and robustness. |

### Discrepancies, different denominators and superseded results

| Potential collision | What the files actually say | Current authority and presentation consequence |
| --- | --- | --- |
| README “+0.02 to +0.04 across chromosome-grouped folds” | These are rounded **outcome means**. The held-out report includes individual-fold deltas `-0.009883` and `-0.005609`, and a positive `0.072234`. | **heldout_validation.md**, explicitly current in results/README.md. Do not call the README range a per-fold range. |
| README “modest, consistent predictive gain” versus strict fold criterion | The report says every-fold improvement for `4 of 6 outcomes`; K562/En11 and robustness each improve in `4/5`. The README's `28 of 30` is an aggregate description, not six every-fold successes. | **heldout_validation.md** governs the comparison. Its row verdicts preserve inconsistency for the two endpoints. |
| README explanation for negative folds | README records baseline `0.645` and `0.659` and says motif score leaves least room to improve. Report rows are `0.644831` and `0.658526`, both the highest baseline for their respective endpoint. | The rank ordering is visible in **heldout_validation.md**; the causal explanation that limited room caused the negative gains is **UNVERIFIED**. The shared fold is not two independent replication failures. |
| Old versus corrected motif coordinates and mapping | Archived ortholog report: `(91, 111)`, MAPPED `217`, ABSENT `158`, UNDETERMINED `15`; current: `(90, 110)`, `219`, `157`, `14`. Archived raw FIMO below-threshold count `187`; current `189`. | Corrected **pilot_mouse_orthologs.md**, **pilot_mouse_fimo.md**; final comparison authority **pilot_mouse_evidence.md**. The archive is explicitly superseded in results/README.md. |
| Raw mouse motif presence versus retention | Raw window scans report `30` present; final comparison reports `20` retained candidates, `18` nonretention, `63` unresolved, `289` human-weak. | **pilot_mouse_evidence.md** governs eligibility. These are different quantities, not interchangeable estimates. |
| Original conservation FAIL versus corrected PASS | Original archive stops before join. Current report preserves failures: pooled phyloP median difference `-0.065667`; phastCons paired median `-0.001309`, positive fraction `0.455105`. Corrected checks use phyloP and a score-stratified comparison. | **conservation.md** is current; **archive/conservation_original_gate/conservation.md** is retained superseded gate evidence. Do not erase the changed check design. |
| Mammal track size | Original archive labels `470` in a species-count column; current report states `470 assemblies from 431 distinct species`. | **conservation.md**, Track provenance and reproducibility. This audit verified the recorded correction, not the external UCSC page. |
| Scoring FAIL banner versus permission for continuous analysis | scoring_validation.md retains its original FAIL/STOP while its override permits continuous analysis; scores/sign passed, published binary labels did not. | **scoring_validation.md** for the limitation and override; **analysis_dataset.md** for the production outcome. The figure is a diagnostic, not a reproduced silencer classification. |
| Pilot score agreement versus full-library agreement | scoring_validation.md records `333` current hg38 chr8 pilot matches, `336` native chr8 sites, and `7,005/7,005` total published score matches. | **scoring_validation.md**: different cohorts, not contradictory agreement counts. |
| Robustness sample size and FIMO correlation | gate_metrics.md: `1,108`, `0.578253`; conservation.md complete cases: `1,098`, matched FIMO correlation `0.577495`. | Both are current for their scope; **conservation.md / heldout_validation.md** specify conservation-complete evaluation cases. Do not relabel missing conservation as failed robustness. |
| Rounded README versus report precision | Examples: enrichment `5.24` versus `5.243`; median phyloP `0.88` versus `0.881952`; SK-N-SH/En02 gap `0.74` versus `0.736512`. | Linked report is the numeric authority; README is a rounded summary. No numerical disagreement is implied by rounding. |
| Early planning/discovery versus completed results | Discovery leaves assembly unresolved; the design companion has “Intended modeling unit remains a decision” and “Gate-quality concepts awaiting definitions.” | results/README.md supersedes discovery state with assembly/dataset reports; the root README calls the design companion background, not implementation authority. |

## 3. One-sentence claim and supported Q&A

Strongest bounded single sentence available verbatim from [heldout_validation.md](heldout_validation.md), opening verdict:

> Conservation improves held-out prediction in every fold for 4 of 6 outcomes.

Its scope is above-threshold canonical scrambled pairs in the fixed passing contexts. The source also states that the other outcomes fail the every-fold criterion. Their losing fold is fold 1: K562/En11 Δρ `-0.009883`; minimum-percentile robustness Δρ `-0.005609`. The report explicitly says the folds share training sets and their spread is not a confidence interval. Nothing here supplies a formal significance claim about the improvement.

All limitations from the root [README Limitations](../../README.md#limitations), including its compound bullets, are covered below. Answers stay within repository evidence.

| Audience caveat | One-line answer supported by the repository |
| --- | --- |
| Published silencer labels were not reproduced; is the target valid? | The comparison uses continuous scrambled ON−intact OFF and saved minimum percentiles, not binary labels or supplied padj as a silencer FDR (scoring_validation.md; heldout_validation.md). |
| Episomal MPRA does not establish endogenous/chromosomal or coupled-circuit behavior. | Correct: these are reporter outcomes; no integrated or endogenous validation is reported (README Limitations). |
| Are the results about mature neurons, organoids or neural computing? | No: the measured cell lines include SK-N-SH, with no mature-neuron or neural-computing validation (README Limitations). |
| Are these demonstrated NOT gates? | No: measured reporter metrics support candidate selection; coupled switching behavior remains untested (README Limitations). |
| Are the ON/range thresholds biologically calibrated? | They are declared engineering screening choices, and the report includes cutoff sensitivity rather than experimental calibration (gate_metrics.md, Operating-region screen / sensitivity). |
| Does separation measure biological replicate overlap? | It uses published lfcSE and is explicitly uncertainty-standardized, not replicate-SD separation (gate_metrics.md, Metrics and units). |
| Was REST binding or occupancy directly demonstrated? | No occupancy measurement is part of this calculation; the intact/scrambled states are sequence-defined (gate_metrics.md, State definitions). |
| Does scrambling change only the scored core? | Not always: gate_metrics.md records `4,082` pairs also altering adjacent position 111, while the scored core is `(90,110)`. |
| Does robustness mean identical magnitude and a tight OFF state? | No: the candidate table reports raw ranges, their spread and OFF levels separately from percentile consistency (gate_metrics.md, Cross-context selection). |
| Does failed alignment prove absence or establish the ancestral state? | No: the frozen pilot keeps uncertain correspondence separate; the held-out evolutionary predictor is continuous phyloP, not a loss label (pilot_mouse_evidence.md; README design decisions). |
| Is this an independent external validation? | No: chromosomes are held out internally after the cohort and passing contexts were chosen from the existing dataset (heldout_validation.md, Interpretation). |
| Does the mouse pilot validate the additional species? | No: the README explicitly scopes out rheMac10, canFam6, bosTau9 and monDom5. |
| Does conservation cause repression? | The repository claims observational predictive information, not a causal effect of evolutionary retention (README Limitations). |
| Have reference choice and cohort restriction been disentangled? | No: both change between the main descriptive comparisons; the README explicitly says their separate contributions are not isolated. |
| Does FIMO above threshold certify function for every site? | No: the m-value defines a score stratum, and the README acknowledges both weak-site repression and strong sites without repression. |

## 4. Methods narrative: decisions ranked by dependence of the result

This ordering is an editorial prioritization of the **documented dependencies** of the held-out endpoint, not a new estimate of causal importance. It selects three entries from README “Design decisions and why.”

| Priority / slide | Decision a non-specialist needs | Concrete recorded evidence that it mattered |
| --- | --- | --- |
| 1 — slide 5 | **Keep cell/enhancer contexts separate and use matched controls.** A silencer acts against an enhancer; the scrambled counterpart supplies the same element's ON reference. | analysis_dataset.md records SK-N-SH motif/noMotif gaps `0.736512` against En02 and `-0.013649` against En21. gate_metrics.md separates scrambled and NegCtrl rankings because the latter share a context ON value. conservation.md distinguishes all-canonical NegCtrl partial correlations `-0.052010` to `0.039559` from above-threshold scrambled dynamic-range partials `0.206101` to `0.261497`. These differences are observed; assigning their cause exclusively to matching is unverified. |
| 2 — slides 4 → 5 | **Use continuous conservation instead of treating chain mapping as evolutionary presence/absence.** Match the conservation check to its spatial resolution and score cohort. | pilot_mouse_evidence.md records `112` disrupted motif alignments and `289` weak human cores. conservation.md preserves the original failed checks and the revised phyloP paired result: median motif-minus-flank `0.111719`, positive fraction `0.571073`; the corrected strong-canonical/noMotif median difference is `0.750238`. The continuous feature is the actual augmented-model input. |
| 3 — slide 4 | **Resolve the human assembly and require sequence-verified hg38 intervals.** Coordinates must identify the assayed DNA before conservation can be attached. | coordinate_assembly.md: original-coordinate exact sequence matches `47/47` for hg19 versus `10/47` for hg38. liftover_hg19_to_hg38.md admits `12,815/12,866`, excluding `47` mismatches and `4` lift failures. These are measured checks, not an assembly assumption. |

The independent motif-window track is supporting evidence for priority 2: pilot_mouse_orthologs.md records `8` element-only mappings. A full pipeline tour is unnecessary to communicate that an element-level lift can conceal motif-level uncertainty.

For slide 7 credibility, the separate held-out report supplies a necessary evaluation statement: training-only rank preprocessing, no tuning, whole chromosome/cluster components kept together, and paired model scores on identical complete cases. That evaluation is documented in heldout_validation.md rather than being an additional entry in the README's design-decision table.

## 5. Gaps and risks

### Missing visuals: what existing data can and cannot supply

No new figure design is proposed here; these are content gaps and their verified data availability.

| Missing content | Committed support | Existing local support / boundary |
| --- | --- | --- |
| Slide 7 baseline-versus-augmented comparison | Root README has a committed **rounded summary table**; `results/folds/heldout_counts.csv` and assignments provide fold membership/counts. | Full-precision means and every fold score already exist in heldout_summary.csv / heldout_scores.csv, but **neither is committed**. A full per-fold comparison cannot be reproduced from committed measurement tables alone. Rendering the saved local scores would not require new model fitting. |
| Fold-construction visual accompanying methods | Committed heldout_assignments.csv, heldout_clusters.csv and heldout_counts.csv. | No such figure exists. These are existing committed data; a visual export would require generation, not a new biological analysis. |
| Data-population or final classification overview | Root README commits selected summary counts/its final comparison table. | The authoritative detailed reports and underlying tables are local and uncommitted. No such overview exists in results/figures/. |
| Matched-construct / rank-model explanation | Committed README and source document the definitions; these are methods descriptions, not measurement tables. | No diagram asset exists in the inventoried directory. This is explanatory content, not a missing experiment. |
| Title, acknowledgements, closing content | README records Gabrielle DeCuir, Vrinda Sehgal, Johns Hopkins Applied Comparative Genomics, Mouri et al./GEO, UCSC and JASPAR attribution. | No dedicated title, acknowledgements or thank-you figure exists. Funding, mentor acknowledgements, presenter identity, contact details and a presentation-ready link/QR asset are **UNVERIFIED** from the inspected sources. No such details are inferred. |

**Would require new analysis or experiments — out of scope:** an independent external-validation result; significance/confidence claims for the incremental prediction gain beyond the saved descriptive fold spread; a test assigning the observed difference separately to reference matching versus score restriction; expanded species, cofactor-feature/model or variant-robustness results; experimentally demonstrated integrated/coupled gates or direct REST occupancy. The fixed outline does not require these results, but the existing files cannot supply them as completed findings. The README identifies the species, cofactor/model and variant work as scoped out.

### README claims versus committed tables

The committed README is itself a source, but a committed sentence is not an independently inspectable measurement table. The Git inventory establishes the following distinctions:

| README claim family | Committed table support | Missing committed supporting evidence |
| --- | --- | --- |
| Exact published score agreement and source-row assertions | Prose claims; no underlying comparison/assertion table committed. | scoring_validation.md, canonical score/author agreement tables and analysis_dataset.md/data are local. |
| Enrichment, top context comparisons, operating medians, conservation-stratum medians | Rounded summary tables **are committed in README.md**. | Full-precision threshold, activity-context, operating-region and conservation tables are not committed. |
| Held-out gain | Rounded six-outcome model means/ranges/counts **are committed in README.md**. Fold memberships/counts are committed CSVs. | heldout_scores.csv, heldout_summary.csv, heldout_predictions.csv and heldout_validation.md are not committed; manifest hashes identify them but do not contain their scores. |
| `28 of 30` positive comparisons and the highest-baseline-negative-fold explanation | The aggregate is committed prose; README tables record outcome-level improvement counts. | Individual fold scores are not committed. The explanatory “least room to improve” claim is not an established causal finding in any inspected table. |
| Candidate eligibility, minimum-rank correlation and candidate quality | Counts/correlation occur in committed README prose; no committed per-candidate measurement table. | gate_cross_context_candidates.csv and coverage/rank-agreement tables are local only. |
| Final mouse categories and raw classification contamination | The four-group partition is a committed README table. | Full correspondence audit, disrupted-alignment counts and rescue observations lack committed measurement tables. |
| “Cleaner” matched reference and weak-population dilution | Methods logic and the compared results are described in the README. | A controlled decomposition of these two changes is absent; the README Limitations explicitly acknowledges this. |

No actual figure file is committed. A fresh checkout therefore lacks all five figure families and their local source CSVs, despite containing their generators and README links. `.gitignore` explains the exclusion; this audit does not stage, commit or alter it.

### Projection and labeling risks grounded in generator settings

Actual projected legibility is **UNVERIFIED for every figure**: screen dimensions, viewing distance and slide scaling are not recorded. The code supports identifying small text and dense labeling, not declaring that a given audience would be unable to read it. No font enlargement or figure regeneration was performed.

| Figure | Verified canvas/font settings | Specific risk or semantic limit |
| --- | --- | --- |
| Candidate top 10 | `12 × 8.5` inches; global font `11`; title `16`; subtitle `10`; two-column legend `8.5`, below axes; bottom margin `0.32`. | Long element IDs in a small external legend; dense lines. Axes inherit settings rather than having an explicit larger font. **Projection readiness UNVERIFIED.** |
| Operating region | `11 × 8` inches; global `11`; axes `12`; title `16`; per-point labels `9`; subtitle/screen text `10`; context footer `9`. | Twenty labeled contexts plus a footer; code performs label repulsion but does not verify a projected layout. Small labels deserve attention. Also preserve its mixed-reference scope. |
| Scoring diagnostic | `10 × 8` inches, four panels; global `11`; title `16`; panel annotations `10`; footnotes `9`; diagnostic warning `11`. | The small footnotes qualify the endpoint and intervals; losing them would change the scientific meaning. This is not a score-agreement plot. |
| Mouse flow | `10 × 6.4` inches; global `11`; title `18`; explanatory notes `10`; source footer `9`; no axes. | Small text carries both denominator and raw-call warnings; removing it invites a retention/loss misreading. |
| Conservation strata | `12 × 4.8` inches, two panels; global `11`; legend `10`, two columns; bottom margin `0.27`; no explicit enlarged axis/title font. | Wide two-panel composition with long axis labels and a shared legend; projection readability remains unverified. It shows distributions, not predictive gain or proven bimodality. |

All five generators save PNG at `dpi=300` and also save PDF/SVG. Resolution alone does not verify readability. Stored SVG canvas sizes agree with the reported figure sizes. Current SVG labels were inspected; no rendering or projection test was performed.

### Final boundary for the talk

The repository supports a talk about **modest added prediction of reporter gate outcomes within a selected strong-motif cohort**, with an explicit distinction between descriptive correlations and chromosome-held-out comparisons. It does not support unqualified functional/nonfunctional labels, evolutionary-loss calls from failed mapping, causal conservation claims, six-outcome every-fold success, or demonstrated transcriptional circuits. Keep the unreproduced binary labels, original failed conservation gate and two negative fold-outcome comparisons available for questions.
