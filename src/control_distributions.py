"""Compare GM12878 control and motif activity spreads.

Each run1 row is one element in one enhancer. Statistics use every finite
log2FoldChange in that cell and group. Enhancers are not averaged. The
verdict applies a fixed IQR-ratio cutoff chosen by hand, not calibrated, and does not depend on the
figure. ctrl_mean and exp_mean are summarized the same way; the run1 tables
have no baseMean column.
"""

import os
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src import config

RAW = config.RAW_DIR / "scoring_validation"
OUT = config.TABLES_DIR / "control_distributions.csv"
FIGURE = "control_distributions"
REFERENCES = config.ROOT / "references"
# File key to displayed cell line. Matches src.dataset.CELLS.
CELLS = {"GM12878": "GM12878", "HepG2": "HepG2", "K562": "K562", "SKNSH": "SK-N-SH"}
CELL_ORDER = tuple(config.CELL_TYPES)
GROUPS = ("NegCtrl", "scrambled", "motif")
SCRAMBLED = ("scrambled", "scrambled,SNP")
EXPECTED_UNIQUE = {"NegCtrl": 506, "scrambled": 5866}
TARGET = "GM12878"
# 0.67 and 0.05 are hand-chosen reporting conventions with no calibration behind
# them: 0.67 marks "about two thirds the spread of the other lines" and MARGIN
# flags ratios close enough to the cutoff that the label should not be trusted.
# The ratios themselves carry the evidence; the label is a reading aid.
CUTOFF = 0.67
MARGIN = 0.05
DEPTH_COLUMNS = ("ctrl_mean", "exp_mean")
REFERENCE_TERMS = (
    "delivery",
    "transfect",
    "electroporat",
    "nucleofect",
    "lentivir",
    "protocol",
)


def read_run1():
    """Load activity and the two mean columns from the four cached run1 tables."""
    frames = []
    usecols = ["ID", "project", "log2FoldChange", *DEPTH_COLUMNS]
    for original, cell in CELLS.items():
        path = RAW / f"RESTscreen_derived_{original}_results.run1.txt.gz"
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        missing = [column for column in usecols if column not in header]
        if missing:
            raise ValueError(
                f"{path.name} lacks {missing}. The run1 tables have no baseMean "
                "column; ctrl_mean and exp_mean are the depth fields."
            )
        table = pd.read_csv(path, sep="\t", usecols=usecols, low_memory=False)
        table["cell_type"] = cell
        frames.append(table)
    source = pd.concat(frames, ignore_index=True)
    for column in ("log2FoldChange", *DEPTH_COLUMNS):
        source[column] = pd.to_numeric(source[column], errors="coerce")
    source["group"] = source.project.map(_group)
    selected = source[source.group.notna()].copy()
    if selected.ID.isna().any() or not selected.ID.str.contains("^", regex=False).all():
        raise ValueError("A selected construct ID does not contain '^'")
    selected["element_id"] = selected.ID.str.split("^", n=1).str[1]
    if selected.element_id.eq("").any() or selected.element_id.isna().any():
        raise ValueError("A selected construct ID has no element after '^'")
    return selected


def _group(project):
    if project == "NegCtrl":
        return "NegCtrl"
    if project in SCRAMBLED:
        return "scrambled"
    if project == "motif":
        return "motif"
    return np.nan


def _measured(values):
    numeric = pd.to_numeric(values, errors="coerce")
    return numeric[np.isfinite(numeric.to_numpy())]


def summarize(frame):
    """Counts and observed-activity spread for each cell and construct group."""
    rows = []
    for cell in CELL_ORDER:
        for group in GROUPS:
            subset = frame[frame.cell_type.eq(cell) & frame.group.eq(group)]
            measured = _measured(subset.log2FoldChange)
            if len(measured) < 2:
                raise ValueError(f"{cell} {group} has fewer than 2 measured activities")
            rows.append(
                {
                    "record": "distribution",
                    "cell_type": cell,
                    "group": group,
                    "n_rows": len(subset),
                    "n_unique_elements": int(subset.element_id.nunique()),
                    "n_measured": len(measured),
                    "n_missing": len(subset) - len(measured),
                    "median": float(measured.median()),
                    "iqr": float(measured.quantile(0.75) - measured.quantile(0.25)),
                    "sd": float(measured.std(ddof=1)),
                    "p05": float(measured.quantile(0.05)),
                    "p95": float(measured.quantile(0.95)),
                }
            )
    return pd.DataFrame(rows)


def compare_counts(summary):
    """Say whether unique IDs match the source note. Do not replace observed counts."""
    lines = []
    for cell in CELL_ORDER:
        for group, expected in EXPECTED_UNIQUE.items():
            observed = int(
                summary.loc[
                    summary.cell_type.eq(cell) & summary.group.eq(group), "n_unique_elements"
                ].iloc[0]
            )
            status = "matches" if observed == expected else "does not match"
            lines.append(
                f"{cell} {group}: {observed:,} unique elements; source note {expected:,}; {status}"
            )
    return lines


def iqr_ratios(summary):
    """GM12878 IQR divided by the median IQR of the other three lines."""
    rows = []
    for group in GROUPS:
        part = summary[summary.group.eq(group)]
        target = float(part.loc[part.cell_type.eq(TARGET), "iqr"].iloc[0])
        others = part.loc[~part.cell_type.eq(TARGET), "iqr"]
        baseline = float(others.median())
        if not np.isfinite(baseline) or baseline == 0:
            raise ValueError(f"{group} reference IQR is zero or non-finite")
        ratio = target / baseline
        rows.append(
            {
                "record": "ratio",
                "group": group,
                "gm12878_iqr": target,
                "other_median_iqr": baseline,
                "ratio": ratio,
                "near_cutoff": bool(abs(ratio - CUTOFF) <= MARGIN),
                "cutoff": CUTOFF,
                "margin": MARGIN,
            }
        )
    return pd.DataFrame(rows)


def verdict(ratios):
    """Apply the cutoff. A ratio within 0.05 replaces a clean label with BORDERLINE."""
    by_group = dict(zip(ratios.group, ratios.ratio, strict=True))
    if ratios.near_cutoff.any():
        label = "BORDERLINE"
    elif by_group["NegCtrl"] < CUTOFF and by_group["scrambled"] < CUTOFF:
        label = "TECHNICAL FLOOR"
    elif (
        by_group["NegCtrl"] >= CUTOFF
        and by_group["scrambled"] >= CUTOFF
        and by_group["motif"] < CUTOFF
    ):
        label = "BIOLOGY"
    else:
        label = "NEITHER"
    return pd.DataFrame(
        [{"record": "verdict", "verdict": label, "cutoff": CUTOFF, "margin": MARGIN}]
    )


def depth_summary(frame):
    """Median and quartiles of ctrl_mean and exp_mean for each cell and group."""
    rows = []
    for cell in CELL_ORDER:
        for group in GROUPS:
            subset = frame[frame.cell_type.eq(cell) & frame.group.eq(group)]
            for column in DEPTH_COLUMNS:
                measured = _measured(subset[column])
                if measured.empty:
                    raise ValueError(f"{cell} {group} {column} has no measured values")
                rows.append(
                    {
                        "record": "depth",
                        "cell_type": cell,
                        "group": group,
                        "depth_column": column,
                        "n_measured": len(measured),
                        "q25": float(measured.quantile(0.25)),
                        "median": float(measured.median()),
                        "q75": float(measured.quantile(0.75)),
                    }
                )
    return pd.DataFrame(rows)


def depth_ratios(depth):
    """GM12878 median divided by the median of the other three cell medians."""
    rows = []
    for column in DEPTH_COLUMNS:
        for group in GROUPS:
            part = depth[depth.depth_column.eq(column) & depth.group.eq(group)]
            target = float(part.loc[part.cell_type.eq(TARGET), "median"].iloc[0])
            others = part.loc[~part.cell_type.eq(TARGET), "median"]
            baseline = float(others.median())
            if not np.isfinite(baseline) or baseline == 0:
                raise ValueError(f"{column} {group} reference median is zero or non-finite")
            rows.append(
                {
                    "record": "depth_ratio",
                    "group": group,
                    "depth_column": column,
                    "gm12878_median": target,
                    "other_median": baseline,
                    "ratio": target / baseline,
                }
            )
    return pd.DataFrame(rows)


def depth_note(frame):
    """Record whether ctrl_mean is the same distribution in every cell line."""
    identical = True
    for group in GROUPS:
        samples = []
        for cell in CELL_ORDER:
            values = frame.loc[frame.cell_type.eq(cell) & frame.group.eq(group), "ctrl_mean"]
            samples.append(np.sort(values.to_numpy(), kind="mergesort"))
        same = all(
            sample.shape == samples[0].shape
            and np.array_equal(sample, samples[0], equal_nan=True)
            for sample in samples[1:]
        )
        if not same:
            identical = False
            break
    text = (
        "ctrl_mean is identical across cell lines"
        if identical
        else "ctrl_mean is not identical across cell lines"
    )
    return pd.DataFrame([{"record": "depth_note", "note": text}]), text


def draw(summary_source, directory):
    """One figure, three construct groups, cell line on the category axis."""
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 4.6), sharey=True)
    for ax, group in zip(axes, GROUPS, strict=True):
        samples = []
        for cell in CELL_ORDER:
            values = summary_source.loc[
                summary_source.cell_type.eq(cell) & summary_source.group.eq(group),
                "log2FoldChange",
            ]
            samples.append(_measured(values).to_numpy())
        ax.violinplot(samples, showmedians=True, showextrema=True)
        ax.set_xticks(range(1, len(CELL_ORDER) + 1), CELL_ORDER, rotation=20, ha="right")
        ax.set_title(group)
        ax.set_xlabel("cell line")
    axes[0].set_ylabel("log2FoldChange")
    fig.suptitle("Run1 activity by cell line and construct group", fontsize=12)
    fig.tight_layout()
    paths = []
    for ext in ("png", "pdf", "svg"):
        path = directory / f"{FIGURE}.{ext}"
        fig.savefig(path, dpi=300, facecolor="white")
        paths.append(path)
    plt.close(fig)
    return paths


def references_report():
    """List references/ and say whether a delivery protocol is present. Do not fetch."""
    files = sorted(path for path in REFERENCES.rglob("*") if path.is_file())
    lines = [f"references/ contains {len(files)} files:"]
    lines.extend(f"  {path.relative_to(REFERENCES).as_posix()}" for path in files)
    hits = []
    for path in files:
        if path.suffix.lower() not in {".md", ".txt", ".json", ".rst"}:
            continue
        text = path.read_text(errors="replace").lower()
        found = [term for term in REFERENCE_TERMS if term in text]
        if found:
            hits.append(f"{path.name}: {', '.join(found)}")
    if hits:
        lines.append("Delivery-related terms found:")
        lines.extend(f"  {hit}" for hit in hits)
    else:
        lines.append(
            "None of these files mention delivery, transfection, electroporation, "
            "nucleofection, lentivirus, or protocol. README.md and "
            "re1_coordinate_validation.json record five Table S2 oligos for the "
            "MA0138.2 coordinate convention. The Mouri et al. methods are not in "
            "references/."
        )
    return lines


def publish(table, source):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    config.FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="control-distributions-", dir=config.RESULTS_DIR) as tmp:
        staging = Path(tmp)
        csv_path = staging / OUT.name
        table.to_csv(csv_path, index=False, float_format="%.17g")
        figures = draw(source, staging)
        os.replace(csv_path, OUT)
        for path in figures:
            os.replace(path, config.FIGURES_DIR / path.name)


def main():
    source = read_run1()
    summary = summarize(source)
    ratios = iqr_ratios(summary)
    decision = verdict(ratios)
    depth = depth_summary(source)
    depth_ratio = depth_ratios(depth)
    note, note_text = depth_note(source)
    table = pd.concat(
        [summary, ratios, decision, depth, depth_ratio, note], ignore_index=True
    )
    publish(table, source)
    counts = compare_counts(summary)
    print("\n".join(counts))
    shown = summary[
        [
            "cell_type",
            "group",
            "n_rows",
            "n_unique_elements",
            "n_measured",
            "n_missing",
            "median",
            "iqr",
            "sd",
            "p05",
            "p95",
        ]
    ]
    print(shown.to_string(index=False, float_format=lambda value: f"{value:.4f}"))
    for row in ratios.itertuples(index=False):
        print(
            f"{row.group}: GM12878 IQR {row.gm12878_iqr:.4f} / "
            f"other median IQR {row.other_median_iqr:.4f} = {row.ratio:.4f}"
        )
    label = decision.verdict.iloc[0]
    print(f"Verdict: {label} (cutoff {CUTOFF:.2f}, borderline within {MARGIN:.2f})")
    print(note_text)
    depth_shown = depth[
        ["cell_type", "group", "depth_column", "n_measured", "q25", "median", "q75"]
    ]
    print(depth_shown.to_string(index=False, float_format=lambda value: f"{value:.4g}"))
    for row in depth_ratio.itertuples(index=False):
        print(
            f"{row.depth_column} {row.group}: GM12878 median {row.gm12878_median:.4g} / "
            f"other median {row.other_median:.4g} = {row.ratio:.4f}"
        )
    print("\n".join(references_report()))
    print(f"Table: {OUT.relative_to(config.ROOT)}")
    print(f"Figure: {config.FIGURES_DIR.relative_to(config.ROOT)}/{FIGURE}.png")


if __name__ == "__main__":
    main()
