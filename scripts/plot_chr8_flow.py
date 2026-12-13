"""Chr8 RE1 liftover flow for a single-column manuscript figure.

Reads ``data/processed/pilot_mouse/fimo_scores.csv`` when that file is present.
``FALLBACK_COUNTS`` is used only if the file is missing or ``--use-fallback``
is set. Writes two figures, each as a vector PDF and a 300 dpi PNG. The Sankey uses a
colorblind-safe palette; the alluvial stays greyscale:

- ``chr8_pilot_sankey`` — source, liftover, and FIMO as three node columns
- ``chr8_pilot_alluvial`` — two stacked bars with connecting bands

Stage-2 percentages are of the mapped parent, not of all 390 elements.
There is no title; the caption belongs in the manuscript.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Polygon, Rectangle

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SCORES = ROOT / "data" / "processed" / "pilot_mouse" / "fimo_scores.csv"
DEFAULT_OUT = ROOT / "results" / "figures"

# Pipeline snapshot used only when --use-fallback is passed explicitly.
# Chr8 canonical RE1s, minMatch 0.5, FIMO MA0138.2, present at score >= 20.86.
# These must match the counts the scores table produces; the earlier values
# (217/158/15 and 189 absent) predated the motif-coordinate correction and
# disagreed with every report.
FALLBACK_COUNTS = {
    "n": 390,
    "lift": {"mapped": 219, "absent": 157, "undetermined": 14},
    "fimo": {"present": 30, "absent": 189, "no_hit": 0},
}

# Alluvial stays greyscale. Terminal outcomes are the light grey.
BLACK = "#141414"
SOURCE = "#2E2E2E"
MAPPED = "#4A4A4A"
TERMINAL = "#D3D3D3"
TEXT = "#1A1A1A"
WHITE = "#FFFFFF"
HEADER = "#333333"

# Paul Tol bright / Okabe–Ito. Present is the darkest chromatic color so the
# retained-motif path stays the emphasis when the page is printed in grey.
SANKEY_COLORS = {
    "source": "#332288",
    "mapped": "#0072B2",
    "absent": "#E69F00",
    "undetermined": "#CC79A7",
    "present": "#009E73",
    "no_hit": "#BBBBBB",
    "motif_absent": "#56B4E9",
}

FONT = 7.5
HEADER_SIZE = 7.0
FIG_W = 3.5
FIG_H = 2.9


def _sans() -> str:
    """Prefer a face that journal production can embed; fall back to DejaVu."""
    for name in ("Arial", "Helvetica", "DejaVu Sans"):
        try:
            font_manager.findfont(name, fallback_to_default=False)
        except ValueError:
            continue
        return name
    return "DejaVu Sans"


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [_sans()],
            "font.size": FONT,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
        }
    )


def _label(name: str, count: int, parent: int) -> str:
    return f"{name}\n{count} ({100.0 * count / parent:.1f}%)"


def _ink(fill: str) -> str:
    """White on deep fills, black on light ones."""
    red, green, blue = (int(fill[i : i + 2], 16) / 255 for i in (1, 3, 5))

    def channel(value: float) -> float:
        if value <= 0.04045:
            return value / 12.92
        return ((value + 0.055) / 1.055) ** 2.4

    luminance = 0.2126 * channel(red) + 0.7152 * channel(green) + 0.0722 * channel(blue)
    return WHITE if luminance < 0.36 else TEXT


def load_counts(path: Path, use_fallback: bool) -> tuple[dict, str]:
    """Return counts and a short description of where they came from."""
    # A missing scores table is an error, never a silent substitution: drawing a
    # stale snapshot would publish a figure that contradicts the reports.
    if not use_fallback and not path.is_file():
        raise FileNotFoundError(
            f"{path} not found. Run the pilot scoring stage, or pass --use-fallback "
            "to draw the recorded snapshot on purpose."
        )
    if use_fallback:
        counts = {
            "n": FALLBACK_COUNTS["n"],
            "lift": dict(FALLBACK_COUNTS["lift"]),
            "fimo": dict(FALLBACK_COUNTS["fimo"]),
        }
        source = "FALLBACK_COUNTS"
    else:
        counts = _counts_from_csv(path)
        source = str(path.relative_to(ROOT))
    _validate(counts)
    return counts, source


def _counts_from_csv(path: Path) -> dict:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"{path} has no rows")
    lift = {"mapped": 0, "absent": 0, "undetermined": 0}
    fimo = {"present": 0, "absent": 0, "no_hit": 0}
    call_key = {"MAPPED": "mapped", "ABSENT": "absent", "UNDETERMINED": "undetermined"}
    motif_key = {"present": "present", "absent": "absent", "no_hit": "no_hit"}
    for row in rows:
        call = row["call"].strip().upper()
        motif = row["motif_status"].strip().lower()
        if call not in call_key:
            raise SystemExit(f"Unexpected call {call!r} in {path.name}")
        lift[call_key[call]] += 1
        if call == "MAPPED":
            if motif not in motif_key:
                raise SystemExit(f"MAPPED element has motif status {motif!r}")
            fimo[motif_key[motif]] += 1
        elif motif != "unscored":
            raise SystemExit(f"{call} element has motif status {motif!r}, expected unscored")
    return {"n": len(rows), "lift": lift, "fimo": fimo}


def _validate(counts: dict) -> None:
    lift, fimo, n = counts["lift"], counts["fimo"], counts["n"]
    if sum(lift.values()) != n:
        raise SystemExit(f"Liftover counts {lift} do not sum to {n}")
    if sum(fimo.values()) != lift["mapped"]:
        raise SystemExit(f"FIMO counts {fimo} do not sum to mapped {lift['mapped']}")
    if min(n, *lift.values(), *fimo.values()) < 0:
        raise SystemExit(f"Negative count in {counts}")


def _figure() -> tuple[plt.Figure, plt.Axes]:
    fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor=WHITE)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, FIG_W)
    ax.set_ylim(0, FIG_H)
    ax.axis("off")
    return fig, ax


def _ribbon(
    ax: plt.Axes,
    x0: float,
    x1: float,
    y0b: float,
    y0t: float,
    y1b: float,
    y1t: float,
    color: str,
) -> None:
    """Smooth band. Ends are extended slightly so they tuck under the nodes."""
    n = 40
    xs: list[float] = []
    top: list[float] = []
    bot: list[float] = []
    pad = 0.012
    left, right = x0 - pad, x1 + pad
    for i in range(n):
        t = i / (n - 1)
        s = t * t * (3.0 - 2.0 * t)
        xs.append(left + (right - left) * t)
        top.append(y0t + (y1t - y0t) * s)
        bot.append(y0b + (y1b - y0b) * s)
    points = list(zip(xs, top, strict=True)) + list(zip(reversed(xs), reversed(bot), strict=True))
    ax.add_patch(
        Polygon(points, closed=True, facecolor=color, edgecolor="none", linewidth=0, zorder=1)
    )


def _node(ax: plt.Axes, x0: float, x1: float, y0: float, y1: float, face: str) -> None:
    ax.add_patch(
        Rectangle(
            (x0, y0),
            x1 - x0,
            y1 - y0,
            facecolor=face,
            edgecolor=face,
            linewidth=0,
            zorder=3,
            joinstyle="miter",
            clip_on=False,
        )
    )


def _text(
    ax: plt.Axes,
    x: float,
    y: float,
    text: str,
    ha: str,
    va: str,
    color: str,
    size: float = FONT,
) -> None:
    ax.text(
        x,
        y,
        text,
        ha=ha,
        va=va,
        color=color,
        fontsize=size,
        linespacing=1.15,
        zorder=5,
        clip_on=False,
    )


def _gapped(
    items: list[tuple[str, int]], y_top: float, y_bottom: float, gap: float
) -> dict[str, tuple[float, float]]:
    """Top-to-bottom boxes. Values are (bottom, top) in inches."""
    total = sum(count for _, count in items)
    usable = (y_top - y_bottom) - gap * (len(items) - 1)
    if total <= 0 or usable <= 0:
        raise SystemExit("Cannot stack zero counts in a non-positive height")
    scale = usable / total
    y = y_top
    boxes: dict[str, tuple[float, float]] = {}
    for index, (key, count) in enumerate(items):
        height = count * scale
        boxes[key] = (y - height, y)
        y -= height
        if index < len(items) - 1:
            y -= gap
    return boxes


def _header(ax: plt.Axes, x: float, y_top: float, title: str, subtitle: str = "") -> None:
    _text(
        ax,
        x,
        y_top + (0.22 if subtitle else 0.08),
        title,
        "center",
        "bottom",
        HEADER,
        HEADER_SIZE,
    )
    if subtitle:
        _text(ax, x, y_top + 0.07, subtitle, "center", "bottom", HEADER, HEADER_SIZE)


def _layout_warnings(fig: plt.Figure) -> list[str]:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, height = fig.canvas.get_width_height()
    texts = [text for axis in fig.axes for text in axis.texts if text.get_text().strip()]
    boxes = []
    warnings = []
    for text in texts:
        box = text.get_window_extent(renderer)
        if box.x0 < -1 or box.y0 < -1 or box.x1 > width + 1 or box.y1 > height + 1:
            warnings.append(f"outside figure: {text.get_text()!r}")
        boxes.append((text.get_text().split("\n", 1)[0], box))
    for index, (name, box) in enumerate(boxes):
        for other, other_box in boxes[index + 1 :]:
            if box.overlaps(other_box):
                warnings.append(f"overlap: {name!r} and {other!r}")
    return warnings


def _save(fig: plt.Figure, stem: Path) -> list[str]:
    warnings = _layout_warnings(fig)
    stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(stem.with_suffix(".pdf"), facecolor=WHITE)
    fig.savefig(stem.with_suffix(".png"), dpi=300, facecolor=WHITE)
    plt.close(fig)
    return warnings


def _stage2(counts: dict) -> list[tuple[str, int, str, str]]:
    """Flows leaving Mapped: key, count, label, fill. Present stays first and darkest."""
    fimo = counts["fimo"]
    flows = [("present", fimo["present"], "Motif present", BLACK)]
    if fimo["no_hit"]:
        flows.append(("no_hit", fimo["no_hit"], "No hit", TERMINAL))
    flows.append(("motif_absent", fimo["absent"], "Motif absent", TERMINAL))
    return flows


def draw_sankey(counts: dict, out: Path) -> list[str]:
    """Three columns: chr8 total, liftover outcome, FIMO outcome."""
    fig, ax = _figure()
    n = counts["n"]
    lift = counts["lift"]
    flows = _stage2(counts)
    # Inches. Nodes are narrow; thick-flow labels sit on the bands.
    x_source = (0.16, 0.40)
    x_mid = (1.42, 1.64)
    x_right = (2.50, 2.72)
    y_top = 2.42
    # Extra separation so the 15-element band does not visually join Absent.
    gap = 0.09
    order = [
        ("mapped", lift["mapped"]),
        ("absent", lift["absent"]),
        ("undetermined", lift["undetermined"]),
    ]
    stage1 = _gapped(order, y_top, 0.22, gap)
    heights = {key: top - bot for key, (bot, top) in stage1.items()}
    y = y_top
    slices: dict[str, tuple[float, float]] = {}
    for key, _count in order:
        slices[key] = (y - heights[key], y)
        y -= heights[key]
    source_bot = y

    _node(ax, *x_source, source_bot, y_top, SANKEY_COLORS["source"])

    names = {"mapped": "Mapped", "absent": "Absent", "undetermined": "Undetermined"}
    for key, _count in order:
        bot, top = stage1[key]
        fill = SANKEY_COLORS[key]
        _ribbon(ax, x_source[1], x_mid[0], *slices[key], bot, top, fill)
        _node(ax, *x_mid, bot, top, fill)
        if key == "undetermined":
            _text(
                ax,
                x_mid[1] + 0.06,
                (bot + top) / 2,
                _label(names[key], lift[key], n),
                "left",
                "center",
                TEXT,
            )
        else:
            _text(
                ax,
                (x_source[1] + x_mid[0]) / 2,
                (slices[key][0] + slices[key][1] + bot + top) / 4,
                _label(names[key], lift[key], n),
                "center",
                "center",
                _ink(fill),
            )

    m_bot, m_top = stage1["mapped"]
    # Same vertical span at both ends, so the split is a straight band rather than a wedge.
    right = _gapped([(key, count) for key, count, _name, _fill in flows], m_top, m_bot, 0.02)
    for key, count, name, _fill in flows:
        bot, top = right[key]
        fill = SANKEY_COLORS[key]
        _ribbon(ax, x_mid[1], x_right[0], bot, top, bot, top, fill)
        _node(ax, *x_right, bot, top, fill)
        if top - bot < 0.28:
            _text(
                ax,
                x_right[1] + 0.06,
                top,
                _label(name, count, lift["mapped"]),
                "left",
                "top",
                TEXT,
            )
        else:
            _text(
                ax,
                (x_mid[1] + x_right[0]) / 2,
                (bot + top) / 2,
                _label(name, count, lift["mapped"]),
                "center",
                "center",
                _ink(fill),
            )

    _header(ax, sum(x_source) / 2, y_top, "chr8 RE1", f"n = {n}")
    _header(ax, sum(x_mid) / 2, y_top, "Liftover")
    _header(ax, sum(x_right) / 2, y_top, "FIMO", "of mapped")
    return _save(fig, out / "chr8_pilot_sankey")


def draw_alluvial(counts: dict, out: Path) -> list[str]:
    """Two stacked bars. Absent and undetermined stop after the liftover bar."""
    fig, ax = _figure()
    n = counts["n"]
    lift = counts["lift"]
    flows = _stage2(counts)
    x_left = (1.02, 1.36)
    x_right = (2.12, 2.46)
    y_top = 2.42
    stage1 = _gapped(
        [
            ("mapped", lift["mapped"]),
            ("absent", lift["absent"]),
            ("undetermined", lift["undetermined"]),
        ],
        y_top,
        0.22,
        0.09,
    )
    faces = {"mapped": MAPPED, "absent": TERMINAL, "undetermined": TERMINAL}
    names = {"mapped": "Mapped", "absent": "Absent", "undetermined": "Undetermined"}
    for key, (bot, top) in stage1.items():
        _node(ax, *x_left, bot, top, faces[key])
        _text(
            ax,
            x_left[0] - 0.07,
            (bot + top) / 2,
            _label(names[key], lift[key], n),
            "right",
            "center",
            TEXT,
        )

    m_bot, m_top = stage1["mapped"]
    right = _gapped([(key, count) for key, count, _name, _fill in flows], m_top, m_bot, 0.02)
    for key, count, name, fill in flows:
        bot, top = right[key]
        _ribbon(ax, x_left[1], x_right[0], bot, top, bot, top, fill)
        _node(ax, *x_right, bot, top, fill)
        anchor_y = top if top - bot < 0.28 else (bot + top) / 2
        anchor_va = "top" if top - bot < 0.28 else "center"
        _text(
            ax,
            x_right[1] + 0.07,
            anchor_y,
            _label(name, count, lift["mapped"]),
            "left",
            anchor_va,
            TEXT,
        )

    _header(ax, sum(x_left) / 2, y_top, "Liftover", f"n = {n}")
    _header(ax, sum(x_right) / 2, y_top, "FIMO", "of mapped")
    return _save(fig, out / "chr8_pilot_alluvial")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, default=DEFAULT_SCORES, help="fimo_scores.csv")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="directory for PDF and PNG")
    parser.add_argument(
        "--use-fallback",
        action="store_true",
        help="draw FALLBACK_COUNTS instead of the CSV",
    )
    args = parser.parse_args(argv)
    _style()
    counts, source = load_counts(args.scores, args.use_fallback)
    lift, fimo = counts["lift"], counts["fimo"]
    print(f"Counts from {source}")
    print(f"  {counts['n']} elements")
    print(
        f"  mapped {lift['mapped']}  absent {lift['absent']}  "
        f"undetermined {lift['undetermined']}"
    )
    print(
        f"  motif present {fimo['present']}  motif absent {fimo['absent']}  "
        f"no hit {fimo['no_hit']}"
    )
    warnings = draw_sankey(counts, args.out) + draw_alluvial(counts, args.out)
    for name in ("chr8_pilot_sankey", "chr8_pilot_alluvial"):
        print(args.out / f"{name}.pdf")
        print(args.out / f"{name}.png")
    if warnings:
        print("Layout warnings:", file=sys.stderr)
        for warning in warnings:
            print(f"  {warning}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
