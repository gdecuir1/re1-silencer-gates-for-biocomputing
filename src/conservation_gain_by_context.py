"""Offline chromosome-held-out conservation gain across all 20 MPRA contexts.

Keep above-m-value canonical scrambled pairs and complete motif phyloP windows.
Remove only context-screen selection. Import the existing fold construction and
rank-linear evaluation unchanged; never pool enhancers or tune a model. Gain is
augmented minus baseline held-out Spearman, NOT partial Spearman. A compressed
raw range does not itself make a rank correlation unmeasurable.
"""

import json
import os
import platform
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from src import config, folds, heldout_validation
from src.conservation_io import verified_elements
from src.dataset import digest, markdown
from src.gate_metrics import MIN_DYNAMIC_RANGE, MIN_ON
from src.variance_split import ENHANCERS

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Keep the full factorial design so a failed usability screen cannot hide a cell line.
CONTEXTS = tuple((cell, enh) for cell in config.CELL_TYPES for enh in ENHANCERS)
# These labels describe the four lines; they do not identify an independent cancer effect.
CANCER = {"GM12878": "non-cancer", "HepG2": "cancer", "K562": "cancer", "SK-N-SH": "cancer"}
# A pragmatic descriptive floor, not a power calculation or proof of stability.
MIN_TEST_N = 30
KEY = ["element_id", "cell_type", "enhancer"]
# Per-base phyloP resolves a 21-base motif; phastCons describes broader conserved blocks.
FEATURE_COLUMNS = ["element_id", "phyloP_motif_mean", "phyloP_motif_coverage_status"]
COLORS = {"GM12878": "#D55E00", "HepG2": "#0072B2", "K562": "#56B4E9", "SK-N-SH": "#00496C"}
CONFOUND = (
    "No cancer effect is identified: with one non-cancer line, cancer status is fully "
    "confounded with that line's identity, lineage and experimental conditions."
)
RAW_PATH = config.PROCESSED_DIR / "gate_metrics.csv"
FEATURE_PATH = config.PROCESSED_DIR / "conservation_features.csv"
REGION_PATH = config.TABLES_DIR / "gate_operating_regions.csv"
MANIFEST_PATH = config.PROCESSED_DIR / "conservation_manifest.json"
GATE_MANIFEST_PATH = config.PROCESSED_DIR / "gate_metrics_manifest.json"


def prepare_cases(gate, features):
    """Audit every eligible source row; exclude missing values without imputation."""
    if gate.duplicated(KEY).any() or features.element_id.duplicated().any():
        raise ValueError("Duplicate gate observation or conservation element")
    if set(gate[["cell_type", "enhancer"]].itertuples(index=False, name=None)) != set(CONTEXTS):
        raise ValueError("Expected exactly the 20 cell/enhancer contexts")
    # The fixed 20.86 m-value restricts motif strength, not context usability.
    # Only sequence-matched scrambled references enter these models.
    source = gate[
        gate.population.eq("motif")
        & gate.reference_type.eq("scrambled")
        & gate.fimo_score.ge(config.M_VALUE)
    ].copy()
    if source[["element_id", "fimo_score"]].drop_duplicates().element_id.duplicated().any():
        raise ValueError("FIMO varies across contexts for an element")
    # A left join preserves missing conservation as an exclusion we can count.
    audit = source.merge(features[FEATURE_COLUMNS], on="element_id", how="left", validate="m:1")
    if len(audit) != len(source):
        raise ValueError("Conservation join changed the row count")
    columns = ["fimo_score", "phyloP_motif_mean", "on_activity", "off_activity", "dynamic_range"]
    if np.isinf(audit[columns].to_numpy(float)).any():
        raise ValueError("Infinite input; missing values must be NaN")
    measured = audit.dropna(subset=["dynamic_range", "on_activity", "off_activity"])
    if not np.allclose(measured.dynamic_range, measured.on_activity - measured.off_activity):
        raise ValueError("Dynamic range must equal scrambled ON minus intact OFF")
    audit["missing_pair"] = audit[["on_activity", "off_activity"]].isna().any(axis=1)
    audit["missing_outcome"] = audit.dynamic_range.isna()
    audit["missing_conservation"] = audit.phyloP_motif_mean.isna()
    audit["incomplete_motif"] = ~audit.phyloP_motif_coverage_status.eq("complete")
    flags = ["missing_pair", "missing_outcome", "missing_conservation", "incomplete_motif"]
    # A partially observed motif is not comparable to the full 21-base feature.
    audit["complete_case"] = ~audit[flags].any(axis=1)
    audit["outcome"] = "dynamic_range"
    audit = (
        audit[[*KEY, *columns, "phyloP_motif_coverage_status", *flags, "complete_case", "outcome"]]
        .sort_values(KEY)
        .reset_index(drop=True)
    )
    return audit[audit.complete_case].copy(), audit


def read_inputs():
    """Verify existing conservation/gate snapshots; no extraction or remote access."""
    manifest = json.loads(MANIFEST_PATH.read_text())
    if not manifest["sanity_gate_passed"] or manifest["m_value"] != config.M_VALUE:
        raise ValueError("Conservation gate or m-value differs from validated inputs")
    # Reuse the validated snapshot rather than silently mixing a newer score or activity table.
    hashes = manifest["inputs"] | manifest["outputs"]
    for path in (RAW_PATH, FEATURE_PATH):
        if digest(path) != hashes[str(path.relative_to(config.ROOT))]:
            raise ValueError(f"Changed conservation/gate snapshot: {path}")
    # Screen labels must describe the same gate measurements used by the model.
    gate_manifest = json.loads(GATE_MANIFEST_PATH.read_text())
    for path in (RAW_PATH, REGION_PATH):
        if digest(path) != gate_manifest["outputs"][str(path.relative_to(config.ROOT))]:
            raise ValueError(f"Changed operating-region snapshot: {path}")
    gate = pd.read_csv(RAW_PATH, low_memory=False)
    features = pd.read_csv(FEATURE_PATH)
    cases, audit = prepare_cases(gate, features)
    return cases, audit, pd.read_csv(REGION_PATH)


def evaluate_contexts(cases, audit, regions, assignments):
    """Use the imported evaluator, withholding undersized/undefined fold estimates."""
    if regions.duplicated(["cell_type", "enhancer"]).any() or set(
        regions[["cell_type", "enhancer"]].itertuples(index=False, name=None)
    ) != set(CONTEXTS):
        raise ValueError("Operating-region table must contain exactly 20 unique contexts")
    if assignments.element_id.duplicated().any() or set(assignments.fold) != set(
        range(config.N_FOLDS)
    ):
        raise ValueError("Invalid shared fold assignments")
    # Check both chromosome blocks and sequence clusters: either can link train and test loci.
    for column in ("chrom", "cluster_id", "component_id"):
        if assignments.groupby(column).fold.nunique().gt(1).any():
            raise ValueError(f"Leakage: {column} crosses folds")
    if not set(cases.element_id) <= set(assignments.element_id):
        raise ValueError("Missing fold assignment")
    rows, score_frames, prediction_frames, coefficient_frames = [], [], [], []
    # Enhancers change both baseline expression and repression; averaging them changes the target.
    for cell, enh in CONTEXTS:
        subset = cases[cases.cell_type.eq(cell) & cases.enhancer.eq(enh)]
        source = audit[audit.cell_type.eq(cell) & audit.enhancer.eq(enh)]
        region = regions[regions.cell_type.eq(cell) & regions.enhancer.eq(enh)].iloc[0]
        # The 1.0/1.0 log2 cutoffs are screening choices, not fitted biological thresholds.
        screen = bool(
            region.median_on >= MIN_ON and region.median_dynamic_range >= MIN_DYNAMIC_RANGE
        )
        if screen != region.usable:
            raise ValueError("Saved screen flag disagrees with the fixed 1.0/1.0 rule")
        count = (
            subset.merge(assignments[["element_id", "fold"]], on="element_id")
            .groupby("fold")
            .size()
        )
        row = dict(
            cell_type=cell,
            enhancer=enh,
            cancer_status=CANCER[cell],
            screen_pass=screen,
            n_source=len(source),
            n_elements=len(subset),
            n_excluded=len(source) - len(subset),
            minimum_test_n=MIN_TEST_N,
            status="measured",
            reason="",
            median_on=region.median_on,
            median_dynamic_range=region.median_dynamic_range,
            median_on_scrambled=region.median_on_scrambled,
            median_dr_scrambled=region.median_dr_scrambled,
            model_cohort_median_dynamic_range=subset.dynamic_range.median(),
            model_cohort_iqr_dynamic_range=(
                subset.dynamic_range.quantile(0.75) - subset.dynamic_range.quantile(0.25)
            ),
        )
        for flag in ("missing_pair", "missing_outcome", "missing_conservation", "incomplete_motif"):
            row[flag] = int(source[flag].sum())
        for fold in range(config.N_FOLDS):
            row[f"fold_{fold}_n_test"] = int(count.get(fold, 0))
            row[f"fold_{fold}_n_train"] = len(subset) - int(count.get(fold, 0))
            for metric in ("baseline_spearman", "augmented_spearman", "gain"):
                row[f"fold_{fold}_{metric}"] = np.nan
        row.update(
            baseline_spearman=np.nan,
            augmented_spearman=np.nan,
            gain=np.nan,
            gain_min=np.nan,
            gain_max=np.nan,
            gain_sd=np.nan,
            folds_improved=0,
        )
        # Suppress the whole comparison instead of reporting only the folds that were estimable.
        if len(count) != config.N_FOLDS or count.min() < MIN_TEST_N:
            row.update(
                status="suppressed_small_fold",
                reason=f"Every test fold requires >= {MIN_TEST_N} elements",
            )
        else:
            try:
                scores, predictions, coefficients = heldout_validation.evaluate(subset, assignments)
            except ValueError as error:
                # These are undefined estimands, not grounds for choosing another model.
                if not str(error).startswith(
                    ("Rank-deficient", "Constant predictions", "Held-out outcome")
                ):
                    raise
                row.update(status="unmeasurable", reason=str(error))
            else:
                # Equal fold weighting matches the original comparison; fold spread is not a
                # confidence interval.
                summary = heldout_validation.summarize(scores).iloc[0]
                row.update(
                    baseline_spearman=summary.baseline_spearman_mean,
                    augmented_spearman=summary.augmented_spearman_mean,
                    gain=summary.delta_mean,
                    gain_min=summary.delta_min,
                    gain_max=summary.delta_max,
                    gain_sd=summary.delta_sd,
                    folds_improved=int(summary.folds_improved),
                    reason=summary.verdict,
                )
                for record in scores.itertuples():
                    row[f"fold_{record.fold}_baseline_spearman"] = record.baseline_spearman
                    row[f"fold_{record.fold}_augmented_spearman"] = record.augmented_spearman
                    row[f"fold_{record.fold}_gain"] = record.delta
                score_frames.append(scores)
                prediction_frames.append(predictions)
                coefficient_frames.append(coefficients)
        rows.append(row)
    return (
        pd.DataFrame(rows),
        *[
            pd.concat(items, ignore_index=True) if items else pd.DataFrame()
            for items in (score_frames, prediction_frames, coefficient_frames)
        ],
    )


def interpretation(table):
    """Describe measured consistency; never infer a floor from small raw magnitude."""
    gm = table[table.cell_type.eq("GM12878")]
    measured = gm[gm.status.eq("measured")]
    # The every-fold rule is descriptive consistency, not a significance or equivalence test.
    consistent = measured[measured.folds_improved.eq(config.N_FOLDS)]
    if measured.empty:
        verdict = "GM12878: (c) unmeasurable under the stated fold/estimability checks."
    elif len(consistent):
        contexts = ", ".join(consistent.enhancer)
        verdict = (
            f"GM12878: (a) gain is present in {contexts}, positive in all five folds. "
            f"{len(consistent)}/{len(gm)} contexts meet that descriptive consistency criterion; "
            f"{len(measured)}/{len(gm)} have estimable held-out comparisons."
        )
    else:
        verdict = (
            "GM12878: (b) consistent gain is not demonstrated under the existing every-fold rule, "
            f"although {len(measured)}/{len(gm)} comparisons are measurable. "
            f"Positive mean gains occur in {int(measured.gain.gt(0).sum())}/{len(measured)} "
            "measured contexts, but none improves in every fold. The evidence is mixed, "
            "not proof of biological absence and not (c) an unmeasurable comparison."
        )
    # Context points share elements and experimental factors, so this association stays descriptive.
    valid = table[table.status.eq("measured")]
    rho = (
        float(spearmanr(valid.median_dynamic_range, valid.gain).statistic)
        if len(valid) > 2 and valid.median_dynamic_range.nunique() > 1 and valid.gain.nunique() > 1
        else np.nan
    )
    direction = "positively" if rho > 0 else "negatively" if rho < 0 else "not monotonically"
    range_text = (
        f"Gain tracks median range {direction} across the {len(valid)} measured contexts "
        f"(descriptive Spearman rho = {rho:.3f})."
        if np.isfinite(rho)
        else "Gain-versus-range association is not estimable."
    )
    return verdict, range_text, rho


def draw(table, directory):
    """Direct-labelled plots; fold ranges are descriptive, never confidence intervals."""
    style = {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.hashsalt": "re1-gain-by-context",
    }
    paths = []

    def save(fig, name):
        for ext in ("png", "pdf", "svg"):
            path = directory / f"{name}.{ext}"
            # Omit timestamps so an unchanged analysis can reproduce identical vector exports.
            metadata = (
                {"CreationDate": None, "ModDate": None}
                if ext == "pdf"
                else ({"Date": None} if ext == "svg" else {})
            )
            fig.savefig(path, dpi=300, facecolor="white", metadata=metadata)
            paths.append(path)
        plt.close(fig)

    with plt.rc_context(style):
        # Sort only the display; no context is selected or excluded based on its observed gain.
        ordered = table.sort_values(
            ["gain", "cell_type", "enhancer"], ascending=[False, True, True]
        )
        fig, ax = plt.subplots(figsize=(4.0, 6.6))
        fig.subplots_adjust(left=0.31, right=0.77, bottom=0.23, top=0.88)
        ax.axvline(0, color="#333333", lw=1)
        for y, row in enumerate(ordered.itertuples()):
            color = COLORS[row.cell_type]
            if row.status == "measured":
                ax.plot([row.gain_min, row.gain_max], [y, y], color=color, lw=1.8)
                ax.plot(
                    row.gain,
                    y,
                    "o",
                    ms=5,
                    mec=color,
                    mew=1.5,
                    mfc=color if row.screen_pass else "white",
                )
                annotation = f"{row.n_elements}  {row.baseline_spearman:.3f}"
            else:
                annotation = f"{row.n_elements:,}   not estimable"
            ax.text(
                1.04, y, annotation, transform=ax.get_yaxis_transform(), va="center", fontsize=8
            )
        ax.text(1.04, 1.025, "n   baseline\n       rho", transform=ax.transAxes, fontsize=8)
        ax.set_yticks(
            range(len(ordered)), [f"{r.cell_type}/{r.enhancer}" for r in ordered.itertuples()]
        )
        for tick, row in zip(ax.get_yticklabels(), ordered.itertuples(), strict=True):
            tick.set_color(COLORS[row.cell_type])
        ax.invert_yaxis()
        ax.set_xlabel("Change in held-out Spearman\n(delta rho; unitless)", fontsize=8)
        ax.tick_params(axis="y", length=0)
        fig.suptitle("Conservation gain across all contexts", y=0.97, fontsize=10)
        fig.text(0.16, 0.935, "Means across five chromosome-grouped folds", fontsize=8)
        handles = [
            Line2D([], [], marker="o", color="none", mec="#444444", mfc=fill, label=label)
            for fill, label in (("#444444", "Screen passes"), ("white", "Screen fails"))
        ]
        fig.legend(
            handles=handles,
            loc="lower center",
            bbox_to_anchor=(0.51, 0.095),
            frameon=False,
            ncol=2,
            fontsize=8,
        )
        fig.text(
            0.05,
            0.025,
            "Whiskers: fold min–max, not confidence intervals.\n"
            "Orange: GM12878 (non-cancer); blues: cancer lines.\n"
            "Screen: median ON and dynamic range >= 1 log2.",
            fontsize=8,
            linespacing=1.6,
        )
        save(fig, "gain_by_context")

        fig, ax = plt.subplots(figsize=(4.0, 4.8))
        fig.subplots_adjust(left=0.21, right=0.97, top=0.87, bottom=0.43)
        ax.axhline(0, color="#777777", lw=0.8)
        ax.axvline(MIN_DYNAMIC_RANGE, color="#777777", ls="--", lw=1)
        for row in table.itertuples():
            if row.status != "measured":
                continue
            color = COLORS[row.cell_type]
            ax.scatter(
                row.median_dynamic_range,
                row.gain,
                s=30,
                edgecolor=color,
                linewidth=1.5,
                facecolor=color if row.screen_pass else "white",
                zorder=3,
            )
            # Offset labels for readability without moving the measured points.
            if row.cell_type == "GM12878":
                ax.annotate(
                    f"GM12878/{row.enhancer}",
                    (row.median_dynamic_range, row.gain),
                    xytext={"En09": (25, -17), "En19": (25, -34), "En21": (-35, 17)}.get(
                        row.enhancer, (6, 8)
                    ),
                    textcoords="offset points",
                    fontsize=8,
                    color=color,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5},
                    arrowprops={"arrowstyle": "-", "color": color, "lw": 0.6},
                )
        ax.text(
            MIN_DYNAMIC_RANGE + 0.02,
            0.97,
            "Range screen:\n1.0 log2",
            va="top",
            transform=ax.get_xaxis_transform(),
            fontsize=8,
        )
        ax.set_xlabel("Median dynamic range\n(ON - OFF; log2 units)")
        ax.set_ylabel("Change in held-out Spearman\n(delta rho; unitless)")
        ax.margins(x=0.12, y=0.35)
        fig.suptitle("Conservation gain versus operating range", y=0.97, fontsize=10)
        handles = [
            Line2D([], [], marker="o", linestyle="none", color=color, label=cell)
            for cell, color in COLORS.items()
        ]
        fig.legend(
            handles=handles,
            loc="lower center",
            bbox_to_anchor=(0.52, 0.23),
            ncol=2,
            frameon=False,
            fontsize=8,
        )
        _, _, rho = interpretation(table)
        relation = "positive" if rho > 0 else "negative" if rho < 0 else "undefined/zero"
        fig.text(
            0.06,
            0.025,
            f"Gain tracks range: {relation}; Spearman rho = {rho:.3f}.\n"
            "Descriptive association. Filled: screen passes; open: fails.\n"
            "The screen also requires median ON >= 1 log2.\n"
            "Range: original mixed-reference median.\n"
            "Models: scrambled pairs only.",
            fontsize=8,
            linespacing=1.5,
        )
        save(fig, "gain_vs_range")
    return paths


def render(table, assignments, fold_counts, historical):
    """Explicit scope, observed GM12878 result and no causal cancer interpretation."""
    verdict, range_text, _ = interpretation(table)
    # Report clustering separately from prediction quality so the split can be audited.
    sizes = assignments.groupby("cluster_id").size()
    cols = [
        "cell_type",
        "enhancer",
        "cancer_status",
        "screen_pass",
        "n_elements",
        "baseline_spearman",
        "augmented_spearman",
        "gain",
        "gain_min",
        "gain_max",
        "folds_improved",
        "status",
    ]
    lines = [
        "# Conservation gain in all cell-line/enhancer contexts",
        f"**{verdict}**",
        CONFOUND,
        "## Fixed analysis and exclusions",
        "Only the usability-screen restriction is removed. Cohort: canonical FIMO >= 20.86, "
        "scrambled references, measured ON and OFF and dynamic range, and completely covered "
        "21-base motif-window phyloP. Missing data are not imputed. The element-level audit "
        "records overlapping exclusion reasons. Each context keeps its own complete cases.",
        "`folds.build_folds` and `heldout_validation.evaluate`/`summarize` are imported unchanged. "
        "Full 200-base sequences use CD-HIT-EST global identity 0.95, coverage 0.95 on both "
        "sequences, both strands, one thread. Whole connected chromosome/cluster components "
        "remain in one shared fold. No tuning, feature selection or outcome-driven splits. "
        "Training-only empirical ranks feed OLS with an intercept: FIMO alone versus FIMO "
        "plus motif-window mean phyloP. Test outcomes enter evaluation only.",
        f"At least **{MIN_TEST_N} test elements in each of {config.N_FOLDS} folds** are required "
        f"(at least {MIN_TEST_N * config.N_FOLDS} complete elements in total). This is a pragmatic "
        "floor to avoid tiny descriptive correlation estimates, not a power calculation or "
        "guarantee of stability. An undersized fold suppresses the whole context comparison; "
        "constant outcomes/predictions or rank-deficient training designs are unmeasurable. "
        "No fold is dropped selectively. A compressed but nonconstant activity distribution "
        "is not itself unmeasurable: Spearman concerns ordering, not raw scale.",
        f"Shared union: **{len(assignments)} elements**, **{len(sizes)} clusters**, largest "
        f"**{int(sizes.max())}**, **{assignments.component_id.nunique()}** connected components. "
        "The expanded union is reclustered with the existing machinery; original validation "
        "files are preserved. " + historical,
        markdown(fold_counts),
        "## All 20 comparisons",
        "Gain = augmented minus baseline held-out Spearman (delta rho, unitless), not partial "
        "Spearman. Means are unweighted across the five folds. Min/max and SD describe folds, "
        "not confidence intervals; training sets overlap. Consistency means positive delta in "
        "all five folds, not a formal significance test. No multiplicity-adjusted p-values "
        "or causal cancer comparison are claimed.",
        markdown(table[cols]),
        "[Summary and per-fold values](gain_by_context.csv) · "
        "[Long fold table](gain_by_context_folds.csv) · "
        "[Complete-case audit](gain_by_context_cases.csv) · "
        "[Predictions](gain_by_context_predictions.csv) · "
        "[Coefficients](gain_by_context_coefficients.csv) · "
        "[Assignments](../folds/gain_by_context_assignments.csv)",
        "## Operating range and interpretation",
        range_text,
        "Screen flags and Figure B's range axis retain the original operating-region "
        "medians (above-threshold, mixed scrambled/NegCtrl references). The CSV also includes "
        "scrambled-only and model-complete-case medians. Neither model includes fallback "
        "outcomes. A passing screen requires both median ON >= 1.0 and median range >= 1.0 "
        "log2 units; the vertical line alone is not the whole screen.",
        "![Fold ranges](../figures/gain_by_context.png)",
        "Figure A: means and fold min–max, explicitly not confidence intervals. Orange is "
        "GM12878; blue shades identify the three cancer lines. Filled markers pass the screen.",
        "![Gain versus range](../figures/gain_vs_range.png)",
        "Figure B: " + range_text + " Contexts share elements and cell/enhancer factors; "
        "this is a descriptive association, not an independent-sample test.",
        "These data cannot distinguish technical measurement compression from broader "
        "cell-specific biology or establish equivalence when a gain is inconsistent. "
        "Positive gain in a screen-failing context does not make that context a usable gate. "
        "The cohort and analysis are internal to the same MPRA dataset, not external replication.",
        "## Reproduction",
        "Run `make gain-by-context PYTHON=.venv/bin/python` with `cd-hit-est` on PATH. "
        "No conservation is re-extracted. The provenance manifest records input/output hashes "
        "and software. [Resource measurements and replay](gain_by_context_run.json). "
        "Nothing under data/ is committed.",
    ]
    return "\n\n".join(lines) + "\n"


def main():
    cases, audit, regions = read_inputs()
    elements = verified_elements()
    elements = elements[elements.element_id.isin(cases.element_id)].copy()
    if set(elements.element_id) != set(cases.element_id):
        raise ValueError("Missing verified sequence for a model element")
    executable = shutil.which("cd-hit-est")
    if executable is None:
        raise RuntimeError("Put the declared cd-hit-est dependency on PATH")
    config.RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="gain-context-", dir=config.RESULTS_DIR) as tmp:
        staging = Path(tmp)
        # Recluster the expanded element union with the existing 0.95 identity/coverage settings.
        # Membership is representative-based, not a guarantee of capturing every related sequence.
        assignments = folds.build_folds(
            elements, output=staging / "assignments.csv", executable=executable
        )
        table, scores, predictions, coefficients = evaluate_contexts(
            cases, audit, regions, assignments
        )
        fold_counts = (
            assignments.groupby("fold")
            .agg(
                n_elements=("element_id", "size"),
                n_clusters=("cluster_id", "nunique"),
                chromosomes=("chrom", lambda x: ",".join(sorted(set(x)))),
            )
            .reset_index()
        )
        # Adding an element can change balanced fold allocation; preserve and compare the old split.
        old_path = config.FOLDS_DIR / "heldout_assignments.csv"
        historical = "Original assignments unavailable for comparison."
        if old_path.is_file():
            old = pd.read_csv(old_path)
            overlap = assignments.merge(
                old, on="element_id", suffixes=("_new", "_old"), validate="1:1"
            )
            historical = (
                "Compared with the original union: "
                f"{len(set(assignments.element_id) - set(old.element_id))} "
                f"new elements; {int(overlap.fold_new.ne(overlap.fold_old).sum())}/{len(overlap)} "
                "shared elements change fold ID."
            )
        outputs = {
            config.TABLES_DIR / "gain_by_context.csv": table,
            config.TABLES_DIR / "gain_by_context_folds.csv": scores,
            config.TABLES_DIR / "gain_by_context_cases.csv": audit,
            config.TABLES_DIR / "gain_by_context_predictions.csv": predictions,
            config.TABLES_DIR / "gain_by_context_coefficients.csv": coefficients,
            config.FOLDS_DIR / "gain_by_context_assignments.csv": assignments,
            config.FOLDS_DIR / "gain_by_context_counts.csv": fold_counts,
        }
        # Stage reports and figures together so a plotting failure leaves prior published results
        # intact.
        destinations = {}
        for destination, frame in outputs.items():
            path = staging / destination.name
            frame.to_csv(path, index=False, float_format="%.17g")
            destinations[destination] = path
        report = staging / "gain_by_context.md"
        report.write_text(render(table, assignments, fold_counts, historical))
        destinations[config.TABLES_DIR / report.name] = report
        for path in draw(table, staging):
            destinations[config.FIGURES_DIR / path.name] = path
        inputs = [
            RAW_PATH,
            FEATURE_PATH,
            REGION_PATH,
            MANIFEST_PATH,
            GATE_MANIFEST_PATH,
            config.HG38_ELEMENTS,
            config.PROCESSED_DIR / "liftover_hg19_to_hg38/element_audit.csv",
            Path(__file__),
            Path(folds.__file__),
            Path(heldout_validation.__file__),
            config.ROOT / "src/config.py",
            config.ROOT / "src/gate_metrics.py",
            config.ROOT / "src/variance_split.py",
            config.ROOT / "src/conservation_io.py",
        ]
        if old_path.is_file():
            inputs.append(old_path)
        manifest = dict(
            m_value=config.M_VALUE,
            min_test_n=MIN_TEST_N,
            n_folds=config.N_FOLDS,
            cdhit_identity=config.CDHIT_IDENTITY,
            cdhit_coverage=config.CDHIT_COVERAGE,
            cdhit_binary_sha256=digest(executable),
            python=platform.python_version(),
            numpy=np.__version__,
            pandas=pd.__version__,
            matplotlib=matplotlib.__version__,
            remote_reads_performed=False,
            cancer_interpretation=CONFOUND,
            inputs={str(p.relative_to(config.ROOT)): digest(p) for p in inputs},
            outputs={str(p.relative_to(config.ROOT)): digest(s) for p, s in destinations.items()},
        )
        manifest_file = staging / "gain_by_context_manifest.json"
        manifest_file.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        destinations[config.TABLES_DIR / manifest_file.name] = manifest_file
        for destination, staged in destinations.items():
            destination.parent.mkdir(parents=True, exist_ok=True)
            os.replace(staged, destination)
    print(interpretation(table)[0])
    print(interpretation(table)[1])
    print(CONFOUND)
    print(
        table[
            [
                "cell_type",
                "enhancer",
                "n_elements",
                "baseline_spearman",
                "gain",
                "gain_min",
                "gain_max",
                "folds_improved",
                "status",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
