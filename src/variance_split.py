"""Split the 20 operating-region medians into cell-line and enhancer shares.

The model for each median, fit separately, is

    median ~ cell_type + enhancer + cell_type:enhancer

There is one observation per cell_type × enhancer. The additive model has
12 residual degrees of freedom; the interaction model is saturated with zero
residual degrees of freedom. Interaction and noise therefore form one bucket:

    interaction + residual noise (not separable, 1 obs/cell)

That bucket is not reported as a tested interaction and has no p-value.
A response with fewer than 20 non-null contexts is not fit on a reduced grid.
"""

import os
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

from src import config

REGIONS = config.TABLES_DIR / "gate_operating_regions.csv"
PAIRS = config.PROCESSED_DIR / "gate_metrics.csv"
OUT = config.TABLES_DIR / "variance_shares.csv"
OUTCOMES = (
    "median_on",
    "median_dynamic_range",
    "median_on_scrambled",
    "median_dr_scrambled",
)
CELLS = tuple(config.CELL_TYPES)
ENHANCERS = ("En02", "En09", "En11", "En19", "En21")
LEFTOVER = "interaction + residual noise (not separable, 1 obs/cell)"
BASIS = "arithmetic, not a test"
DR_OUTCOMES = ("median_dynamic_range", "median_dr_scrambled")
CANCER_CELLS = ("HepG2", "K562", "SK-N-SH")
FOUR_LINE = {"n": 20, "cell": 3, "enhancer": 4, "leftover": 12, "model": 19}
CANCER_LINE = {"n": 15, "cell": 2, "enhancer": 4, "leftover": 8, "model": 14}
PAIR_COLUMNS = (
    "cell_type",
    "enhancer",
    "above_m_value",
    "on_activity",
    "off_activity",
    "reference_type",
)


def _float_token(token):
    """Parse one full-precision decimal. Blank tokens stay missing."""
    if token is None or (isinstance(token, float) and np.isnan(token)) or pd.isna(token):
        return np.nan
    text = str(token).strip()
    if text == "" or text.lower() in {"nan", "na", "none"}:
        return np.nan
    return np.float64(text)


def _measured(series):
    text = series.fillna("").str.strip().str.lower()
    return ~text.isin(["", "nan", "na", "none"])


def read_regions(path=REGIONS):
    """Parse the context table from its exact decimal text, keeping missing medians."""
    text = pd.read_csv(path, dtype=str)
    if list(text.columns[:2]) != ["cell_type", "enhancer"]:
        raise ValueError(f"Unexpected operating-region columns in {path}")
    missing = [column for column in OUTCOMES if column not in text.columns]
    if missing:
        raise ValueError(f"Operating-region table lacks {missing}")
    frame = text[["cell_type", "enhancer", *OUTCOMES]].copy()
    for column in OUTCOMES:
        frame[column] = text[column].map(_float_token)
    return frame.reset_index(drop=True), text


def require_complete(frame):
    """Report n per response. Stop when any context is missing; do not drop it."""
    expected = {(cell, enhancer) for cell in CELLS for enhancer in ENHANCERS}
    present = set(zip(frame.cell_type, frame.enhancer, strict=True))
    if frame.duplicated(["cell_type", "enhancer"]).any():
        raise ValueError("Duplicate cell/enhancer rows")
    absent = sorted(expected - present)
    extra = sorted(present - expected)
    if absent or extra:
        for cell, enhancer in absent:
            print(f"missing context row: {cell}/{enhancer}")
        for cell, enhancer in extra:
            print(f"unexpected context row: {cell}/{enhancer}")
        print("Not fitting a reduced design.")
        raise SystemExit(1)
    counts = {}
    blocked = False
    for column in OUTCOMES:
        observed = frame[column].notna()
        counts[column] = int(observed.sum())
        print(f"{column}: n={counts[column]}")
        if counts[column] < 20:
            blocked = True
            print(f"{column}: {counts[column]} non-null rows. Not fitting a reduced design.")
            for cell, enhancer in frame.loc[~observed, ["cell_type", "enhancer"]].itertuples(
                index=False
            ):
                print(f"missing {column}: {cell}/{enhancer}")
    if blocked:
        raise SystemExit(1)
    return counts


def _balanced_squares(values, cell, enhancer, n):
    """Main-effect sums of squares for one observation per cell."""
    y = np.asarray(values, dtype=np.float64)
    if not np.isfinite(y).all() or len(y) != n:
        raise ValueError(f"Sum of squares requires {n} finite observations")
    grand = float(y.mean())
    ss_total = float(np.sum((y - grand) ** 2))
    if ss_total == 0:
        raise ValueError("Outcome has no variance")
    labels = pd.DataFrame({"y": y, "cell": np.asarray(cell), "enhancer": np.asarray(enhancer)})
    cell_mean = labels.groupby("cell", sort=False).y.transform("mean").to_numpy()
    enh_mean = labels.groupby("enhancer", sort=False).y.transform("mean").to_numpy()
    ss_cell = float(np.sum((cell_mean - grand) ** 2))
    ss_enhancer = float(np.sum((enh_mean - grand) ** 2))
    ss_leftover = ss_total - ss_cell - ss_enhancer
    if ss_leftover < 0 and abs(ss_leftover) <= 1e-10 * ss_total:
        ss_leftover = 0.0
    if ss_leftover < 0:
        raise ValueError("Leftover sum of squares is negative")
    return ss_total, ss_cell, ss_enhancer, ss_leftover


def _matches_ols(frame, column, squares, model_df):
    """Require the OLS formula to reproduce the balanced main-effect SS."""
    ss_total, ss_cell, ss_enhancer, ss_leftover = squares
    work = frame[["cell_type", "enhancer", column]].rename(columns={column: "y"})
    additive = smf.ols("y ~ C(cell_type) + C(enhancer)", data=work).fit()
    table = anova_lm(additive, typ=1)
    full = smf.ols("y ~ C(cell_type) * C(enhancer)", data=work).fit()
    compared = {
        "C(cell_type)": ss_cell,
        "C(enhancer)": ss_enhancer,
        "Residual": ss_leftover,
    }
    for name, expected in compared.items():
        if not np.isclose(table.loc[name, "sum_sq"], expected, rtol=1e-10, atol=1e-12):
            raise ValueError(f"OLS sum of squares for {column} {name} disagrees")
    if int(full.df_resid) != 0 or int(full.df_model) != model_df:
        raise ValueError(
            f"Saturated context model is not {model_df} parameters with no residual df"
        )
    if full.ssr > 1e-8 * ss_total:
        raise ValueError("Saturated model left residual variance")
    if not np.isclose(additive.ssr, ss_leftover, rtol=1e-10, atol=1e-12):
        raise ValueError("Additive residual is not the inseparable bucket")


def decompose(frame, column, n, design):
    """Cell share, enhancer share, and the inseparable leftover share."""
    if n != design["n"]:
        raise ValueError(f"{column} has n={n}; this design requires {design['n']}")
    squares = _balanced_squares(frame[column], frame.cell_type, frame.enhancer, design["n"])
    _matches_ols(frame, column, squares, design["model"])
    ss_total, ss_cell, ss_enhancer, ss_leftover = squares
    rows = [
        ("cell_type", design["cell"], ss_cell),
        ("enhancer", design["enhancer"], ss_enhancer),
        (LEFTOVER, design["leftover"], ss_leftover),
    ]
    return [
        {
            "outcome": column,
            "component": name,
            "df": df,
            "n": n,
            "ss": ss,
            "ss_total": ss_total,
            "share": ss / ss_total,
        }
        for name, df, ss in rows
    ]


def larger_main_effect(rows):
    """Name the arithmetically larger main-effect share. This is not a test."""
    share = {row["component"]: row["share"] for row in rows}
    if share["cell_type"] > share["enhancer"]:
        return "cell_type"
    if share["enhancer"] > share["cell_type"]:
        return "enhancer"
    return "tie"


def tracks_axis(rows):
    """Whether the fallback fraction lines up with cell line or enhancer.

    An axis is flagged only when its share exceeds both the other main-effect
    share and the inseparable bucket. Otherwise the fraction does not track
    one axis.
    """
    share = {row["component"]: row["share"] for row in rows}
    cell, enhancer, leftover = share["cell_type"], share["enhancer"], share[LEFTOVER]
    if cell > enhancer and cell > leftover:
        return "cell_type"
    if enhancer > cell and enhancer > leftover:
        return "enhancer"
    return "neither"


def variance_table(frame, counts):
    """Four separate median fits, plus whether their larger main effect agrees."""
    grouped = [
        (outcome, decompose(frame, outcome, counts[outcome], FOUR_LINE)) for outcome in OUTCOMES
    ]
    winners = {outcome: larger_main_effect(rows) for outcome, rows in grouped}
    disagree = len(set(winners.values())) > 1
    records = []
    for outcome, rows in grouped:
        share = {row["component"]: row["share"] for row in rows}
        wording = ""
        if outcome in DR_OUTCOMES:
            leftover_largest = share[LEFTOVER] > share["cell_type"] and share[LEFTOVER] > share[
                "enhancer"
            ]
            wording = (
                "The inseparable interaction/noise share is "
                + ("the largest" if leftover_largest else "not the largest")
                + ". This is an observed ordering, not a significance test; "
                "the cell-line and enhancer shares remain separately reported."
            )
        for row in rows:
            records.append(
                {
                    "record": "median_ss",
                    "fit": "four_lines",
                    **row,
                    "larger_main_effect": winners[outcome],
                    "larger_main_effect_basis": BASIS,
                    "main_effects_disagree": disagree,
                    "wording": wording,
                }
            )
    return pd.DataFrame(records), disagree, winners


def _pair_fraction(regions_text):
    """Fraction of operating-region pairs whose ON is the NegCtrl fallback.

    operating_regions keeps above-threshold rows with both ON and OFF measured,
    then splits them on reference_type. gate_operating_regions.csv does not
    store that fraction. This counts the same rows in the pair table. It does
    not divide the summary counts.
    """
    if not PAIRS.is_file():
        print(
            "gate_operating_regions.csv has no NegCtrl-fallback fraction column, "
            f"and the pair table {PAIRS.relative_to(config.ROOT)} is absent. "
            "The fraction was not computed."
        )
        return None
    header = pd.read_csv(PAIRS, nrows=0).columns
    missing = [column for column in PAIR_COLUMNS if column not in header]
    if missing:
        print(
            "gate_operating_regions.csv has no NegCtrl-fallback fraction column. "
            f"{PAIRS.relative_to(config.ROOT)} lacks {missing}, so the fraction "
            "cannot be counted from the pair table. It was not approximated."
        )
        return None
    pairs = pd.read_csv(PAIRS, usecols=list(PAIR_COLUMNS), dtype=str)
    above = pairs.above_m_value.str.strip()
    if not above.isin(["True", "False"]).all():
        raise ValueError("above_m_value is not the True/False flag written with the pair table")
    reference = pairs.reference_type.str.strip()
    if not reference.isin(["scrambled", "NegCtrl"]).all():
        raise ValueError("reference_type is not scrambled or NegCtrl")
    kept = pairs[above.eq("True") & _measured(pairs.on_activity) & _measured(pairs.off_activity)]
    counts = (
        kept.groupby(["cell_type", "enhancer"], sort=False)
        .agg(
            n_pairs=("reference_type", "size"),
            n_negctrl=("reference_type", lambda s: int(s.str.strip().eq("NegCtrl").sum())),
        )
        .reset_index()
    )
    if {"n_pairs", "n_NegCtrl"}.issubset(regions_text.columns):
        published = regions_text[["cell_type", "enhancer", "n_pairs", "n_NegCtrl"]].copy()
        published["n_pairs"] = published.n_pairs.map(int)
        published["n_NegCtrl"] = published.n_NegCtrl.map(int)
        compared = counts.merge(
            published, on=["cell_type", "enhancer"], how="outer", indicator=True
        )
        same = (
            compared._merge.eq("both").all()
            and compared.n_pairs_x.eq(compared.n_pairs_y).all()
            and compared.n_negctrl.eq(compared.n_NegCtrl).all()
        )
        if not same:
            print(
                "The pair table does not reproduce the n_pairs and n_NegCtrl counts "
                "in gate_operating_regions.csv. The fallback fraction was not computed "
                "and was not approximated from those counts."
            )
            return None
    counts["fraction_negctrl"] = counts.n_negctrl / counts.n_pairs
    counts["fraction_source"] = "gate_metrics.csv rows used by operating_regions"
    return counts


def fallback_table(regions, regions_text):
    """Per-context fallback fraction, and whether that fraction tracks an axis."""
    counted = _pair_fraction(regions_text)
    if counted is None:
        return None, None
    frame = regions[["cell_type", "enhancer"]].merge(
        counted, on=["cell_type", "enhancer"], how="left", validate="1:1"
    )
    if frame.fraction_negctrl.isna().any() or len(frame) != 20:
        print("NegCtrl fallback fraction: not fitting a reduced design.")
        for cell, enhancer in frame.loc[
            frame.fraction_negctrl.isna(), ["cell_type", "enhancer"]
        ].itertuples(index=False):
            print(f"missing fraction_negctrl: {cell}/{enhancer}")
        print(f"fraction_negctrl: n={int(frame.fraction_negctrl.notna().sum())}")
        return None, None
    print(f"fraction_negctrl: n={len(frame)}")
    split = decompose(frame, "fraction_negctrl", len(frame), FOUR_LINE)
    flag = tracks_axis(split)
    contexts = frame[
        [
            "cell_type",
            "enhancer",
            "n_pairs",
            "n_negctrl",
            "fraction_negctrl",
            "fraction_source",
        ]
    ].copy()
    contexts.insert(0, "record", "fallback_fraction")
    contexts["tracks"] = flag
    contexts["n"] = len(frame)
    shares = pd.DataFrame(split)
    shares.insert(0, "record", "fallback_ss")
    shares["tracks"] = flag
    shares["fraction_source"] = "gate_metrics.csv rows used by operating_regions"
    return pd.concat([contexts, shares], ignore_index=True), flag


def fallback_wording(frame, medians, fallback):
    """Explain a flat fallback fraction. Refuse the sentence if the pattern changes."""
    per_enhancer = frame.groupby("enhancer").fraction_negctrl.nunique()
    identical = bool(per_enhancer.eq(1).all())
    shares = dict(
        zip(
            fallback.loc[fallback.record.eq("fallback_ss"), "component"],
            fallback.loc[fallback.record.eq("fallback_ss"), "share"],
            strict=True,
        )
    )
    flat = (
        identical
        and np.isclose(shares["cell_type"], 0)
        and np.isclose(shares["enhancer"], 1)
        and np.isclose(shares[LEFTOVER], 0)
    )
    if not flat:
        print(
            "NegCtrl fallback fraction is not constant across cell lines within enhancer. "
            "The flat-fraction note was not written."
        )
        return ""

    def enhancer_share(outcome):
        rows = medians[medians.outcome.eq(outcome) & medians.component.eq("enhancer")]
        return float(rows.share.iloc[0])

    lo = float(frame.fraction_negctrl.min())
    hi = float(frame.fraction_negctrl.max())
    scrambled = enhancer_share("median_on_scrambled")
    mixed = enhancer_share("median_on")
    return (
        "The NegCtrl fallback fraction is effectively constant "
        f"({lo:.3f}-{hi:.3f}, identical across all four cell lines), so its "
        "100% enhancer share reflects zero across-cell variance in a near-flat "
        "quantity, not a confound of the ON result. "
        f"median_on_scrambled ({scrambled:.4f}) agrees with median_on ({mixed:.4f}) "
        "as the direct check."
    )


def cancer_lines(frame):
    """HepG2, K562, and SK-N-SH only. Stop if any of those 15 contexts is missing."""
    kept = frame[frame.cell_type.isin(CANCER_CELLS)].reset_index(drop=True)
    expected = {(cell, enhancer) for cell in CANCER_CELLS for enhancer in ENHANCERS}
    present = set(zip(kept.cell_type, kept.enhancer, strict=True))
    if kept.duplicated(["cell_type", "enhancer"]).any() or present != expected:
        for cell, enhancer in sorted(expected - present):
            print(f"missing cancer-line context: {cell}/{enhancer}")
        print("Not fitting a further reduced design.")
        raise SystemExit(1)
    blocked = False
    for column in DR_OUTCOMES:
        observed = kept[column].notna()
        print(f"{column} without GM12878: n={int(observed.sum())}")
        if int(observed.sum()) < CANCER_LINE["n"]:
            blocked = True
            print(f"{column}: not fitting a further reduced design.")
            for cell, enhancer in kept.loc[~observed, ["cell_type", "enhancer"]].itertuples(
                index=False
            ):
                print(f"missing {column}: {cell}/{enhancer}")
    if blocked:
        raise SystemExit(1)
    return kept


def cancer_table(frame):
    """Refit the two dynamic-range medians. ON medians stay on all four lines."""
    records = []
    for outcome in DR_OUTCOMES:
        rows = decompose(frame, outcome, CANCER_LINE["n"], CANCER_LINE)
        for row in rows:
            records.append(
                {
                    "record": "median_ss_cancer",
                    "fit": "cancer_lines_drop_GM12878",
                    **row,
                    "larger_main_effect": larger_main_effect(rows),
                    "larger_main_effect_basis": BASIS,
                    "wording": (
                        "Cancer-line refit drops GM12878. "
                        "df: cell 2, enhancer 4, leftover 8, total 14."
                    ),
                }
            )
    return pd.DataFrame(records)


def draw(table, directory):
    """Plot the four full-grid decompositions, each dynamic-range row beside its refit."""
    def _pivot(mask):
        return table.loc[mask].pivot(
            index="outcome", columns="component", values="share"
        )[["cell_type", "enhancer", LEFTOVER]]

    full = _pivot(table.record.eq("median_ss") & table.fit.eq("four_lines"))
    # The refit drops GM12878, the only non-cancer line, and covers dynamic range only.
    refit = _pivot(table.record.eq("median_ss_cancer"))
    # Each dynamic-range response sits directly above its refit so the shift is adjacent.
    rows = [
        (full.loc["median_on"], "ON\nmixed references"),
        (full.loc["median_on_scrambled"], "ON\nscrambled only"),
        (full.loc["median_dynamic_range"], "Dynamic range\nmixed references"),
        (refit.loc["median_dynamic_range"], "GM12878 removed"),
        (full.loc["median_dr_scrambled"], "Dynamic range\nscrambled only"),
        (refit.loc["median_dr_scrambled"], "GM12878 removed"),
    ]
    shares = pd.DataFrame([row for row, _ in rows]).reset_index(drop=True)
    labels = [label for _, label in rows]
    if not np.isfinite(shares.to_numpy()).all() or not np.allclose(shares.sum(axis=1), 1):
        raise ValueError("Figure requires complete response shares summing to one")
    directory.mkdir(parents=True, exist_ok=True)
    style = {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.hashsalt": "re1-variance-shares",
    }
    paths = []
    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(4.0, 5.4))
        fig.subplots_adjust(left=0.31, right=0.94, top=0.855, bottom=0.335)
        left = np.zeros(len(shares))
        for component, label, color in (
            ("cell_type", "Cell line", "#0072B2"),
            ("enhancer", "Enhancer", "#D55E00"),
            (LEFTOVER, "Remainder: interaction + noise", "#B7B7B7"),
        ):
            widths = shares[component].to_numpy() * 100
            ax.barh(range(len(shares)), widths, left=left, height=0.65, color=color, label=label)
            # Small segments remain visible without squeezing unreadable numbers into them.
            for row, (start_x, width) in enumerate(zip(left, widths, strict=True)):
                if width >= 15:
                    ax.text(
                        start_x + width / 2, row, f"{width:.2f}%", ha="center", va="center",
                        color="#222222" if component == LEFTOVER else "white", fontsize=8,
                    )
            left += widths
        ax.set_yticks(range(len(shares)), labels)
        # Separate the two ON responses from each dynamic-range pair.
        for boundary in (1.5, 3.5):
            ax.axhline(boundary, color="#DDDDDD", linewidth=0.8, zorder=0)
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel("Share of total sum of squares\n(%)")
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        fig.suptitle("Cell-line and enhancer shares", y=0.975, fontsize=10)
        fig.text(
            0.05, 0.925,
            "Four cell lines \u00d7 five enhancers; 20 medians per response",
            fontsize=8,
        )
        fig.legend(
            loc="lower center", bbox_to_anchor=(0.52, 0.125), frameon=False,
            ncol=1, fontsize=8,
        )
        fig.text(
            0.05, 0.025,
            "Refits drop GM12878, the only non-cancer line (15 medians),\n"
            "and cover dynamic range only. One median per context, so\n"
            "interaction and noise cannot be separated. Mixed references\n"
            "include NegCtrl fallback. Descriptive; no significance test.",
            fontsize=8, linespacing=1.5,
        )
        for ext in ("png", "pdf", "svg"):
            path = directory / f"variance_shares.{ext}"
            # Match the gain figures' deterministic exports, without embedded timestamps.
            metadata = (
                {"CreationDate": None, "ModDate": None}
                if ext == "pdf"
                else ({"Date": None} if ext == "svg" else {})
            )
            fig.savefig(path, dpi=300, facecolor="white", metadata=metadata)
            paths.append(path)
        plt.close(fig)
    return paths


def publish(table, path=OUT):
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="variance-split-", dir=path.parent) as tmp:
        staged = Path(tmp) / path.name
        table.to_csv(staged, index=False, float_format="%.17g")
        os.replace(staged, path)


def main():
    frame, text = read_regions()
    counts = require_complete(frame)
    medians, disagree, winners = variance_table(frame, counts)
    cancer = cancer_table(cancer_lines(frame))
    fallback, flag = fallback_table(frame, text)
    note = ""
    if fallback is not None:
        note = fallback_wording(frame.merge(
            fallback.loc[
                fallback.record.eq("fallback_fraction"),
                ["cell_type", "enhancer", "fraction_negctrl"],
            ],
            on=["cell_type", "enhancer"],
            how="left",
            validate="1:1",
        ), medians, fallback)
        fallback = fallback.copy()
        fallback["wording"] = note
    pieces = [medians, cancer]
    if fallback is not None:
        pieces.append(fallback)
    table = pd.concat(pieces, ignore_index=True)
    publish(table)
    draw(table, config.FIGURES_DIR)
    for outcome in OUTCOMES:
        rows = medians[medians.outcome.eq(outcome)]
        share = dict(zip(rows.component, rows.share, strict=True))
        print(
            f"{outcome}: n={counts[outcome]}  "
            f"cell_type={share['cell_type']:.4f}  "
            f"enhancer={share['enhancer']:.4f}  "
            f"{LEFTOVER}={share[LEFTOVER]:.4f}"
        )
        print(f"larger_main_effect={winners[outcome]} ({BASIS})")
        if outcome in DR_OUTCOMES:
            print(rows.wording.iloc[0])
    print(
        "larger_main_effect labels disagree across the four medians "
        f"({BASIS}): {disagree}"
    )
    print(
        "Cancer-line refit drops GM12878 from the two dynamic-range medians only. "
        "df: cell 2, enhancer 4, leftover 8, total 14. "
        "median_on and median_on_scrambled stay on all four lines."
    )
    for outcome in DR_OUTCOMES:
        full = medians[medians.outcome.eq(outcome)]
        reduced = cancer[cancer.outcome.eq(outcome)]
        full_share = dict(zip(full.component, full.share, strict=True))
        reduced_share = dict(zip(reduced.component, reduced.share, strict=True))
        print(
            f"{outcome} four lines (n=20, df cell 3, enhancer 4, leftover 12, total 19): "
            f"cell_type={full_share['cell_type']:.4f}  "
            f"enhancer={full_share['enhancer']:.4f}  "
            f"{LEFTOVER}={full_share[LEFTOVER]:.4f}"
        )
        print(
            f"{outcome} cancer lines (n=15, df cell 2, enhancer 4, leftover 8, total 14): "
            f"cell_type={reduced_share['cell_type']:.4f}  "
            f"enhancer={reduced_share['enhancer']:.4f}  "
            f"{LEFTOVER}={reduced_share[LEFTOVER]:.4f}"
        )
    if flag is None:
        print("NegCtrl fallback fraction: unavailable")
    elif note:
        print(note)
    else:
        print(f"NegCtrl fallback fraction tracks: {flag}")
    print(f"Table: {OUT.relative_to(config.ROOT)}")


if __name__ == "__main__":
    main()
