"""Diagnose the Figure 2B label-union shortfall.

The audit's observed unions are element IDs with log2FoldChange < 0 and
padj <= 0.01 in any enhancer context, pooled across the four run1 tables.
Published totals are the constants 2,657 motif and 486 noMotif. This script
lists the author processed_data directory, searches the cached README for
how those totals were defined, and splits the observed unions by cell line.

It does not write gate.json, does not set an override, and does not build
the dataset.

    python scripts/diagnose_label_union.py
"""

from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.scoring_validation import CELLS, EXPECTED_REPRESSORS, FDR, RAW  # noqa: E402

PROCESSED_DATA = "https://api.github.com/repos/tewhey-lab/duoREST/contents/processed_data?per_page=100"
README = RAW / "author_README.md"
CALL = ("log2FoldChange", "padj")


def list_processed_data() -> list[dict]:
    request = urllib.request.Request(
        PROCESSED_DATA,
        headers={"Accept": "application/vnd.github+json", "User-Agent": "re1-gates-cache"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        payload = json.load(response)
    if not isinstance(payload, list):
        raise ValueError("GitHub contents response was not a file list")
    return payload


def classify(name: str) -> str:
    lower = name.lower()
    if "run2" in lower or "run_2" in lower:
        return "run2"
    if name.endswith(".run1.txt"):
        return "run1 results"
    if "emvar" in lower:
        return "emVAR output"
    if name.startswith("Ref_") and name.endswith(".wa.txt"):
        return "cell-specific window list"
    if "benchmark" in lower:
        return "benchmark results"
    if name.endswith("_fimo.txt") or name == "ref_all_fimo.txt":
        return "FIMO scores"
    if any(token in lower for token in ("label", "silencer", "repressor", "figure2", "fig2")):
        return "possible label table"
    if any(token in lower for token in ("pool", "combined", "union")):
        return "possible pooled table"
    return "other"


def report_directory(entries: list[dict]) -> None:
    print("duoREST processed_data")
    print(f"  {len(entries)} files; no subdirectories" if all(
        item.get("type") == "file" for item in entries
    ) else f"  {len(entries)} entries")
    for item in entries:
        print(f"  {item['size']:10d}  {classify(item['name']):28s}  {item['name']}")
    names = [item["name"] for item in entries]
    print("  run2 files:", [name for name in names if "run2" in name.lower()] or "none")
    print(
        "  pooled/combined/union filenames:",
        [
            name
            for name in names
            if any(token in name.lower() for token in ("pool", "combined", "union"))
        ]
        or "none",
    )
    print(
        "  label/silencer/figure filenames:",
        [
            name
            for name in names
            if any(
                token in name.lower()
                for token in ("label", "silencer", "repressor", "figure", "fig2")
            )
        ]
        or "none",
    )


def report_readme() -> None:
    text = README.read_text()
    print()
    print(f"author README: {README.relative_to(ROOT)}")
    for needle in ("2657", "2,657", "486", "run2", "Figure 2", "figure 2", "FDR"):
        print(f"  occurrences of {needle!r}: {text.count(needle)}")
    run1 = [line.strip() for line in text.splitlines() if "run1" in line or "results.run" in line]
    print("  run1 result paths named in the README:")
    for line in run1:
        print(f"    {line}")
    print(
        "  The README does not define the 2,657 / 486 unions. It loads one run1 "
        "results file per cell (GM12878, HepG2, K562, SKNSH), contrasts each cell "
        "with DNA, and splits oligos into motif and noMotif by ChIP-positive versus "
        "ChIP-negative membership. It never states the published repressor totals "
        "or the filter that produced them."
    )


def called_ids(frame: pd.DataFrame, project: str) -> set[str]:
    """Same element set the audit unions: any context with lfc < 0 and padj <= 0.01."""
    hit = frame[
        frame.project.eq(project) & frame.log2FoldChange.lt(0) & frame.padj.le(FDR)
    ]
    if hit.ID.str.contains("^", regex=False).all() is False or hit.ID.isna().any():
        raise ValueError(f"{project} call rows are missing enhancer^silencer IDs")
    return set(hit.ID.str.split("^").str[1])


def project_ids(frame: pd.DataFrame, project: str) -> set[str]:
    rows = frame[frame.project.eq(project) & frame.ID.notna()]
    return set(rows.ID.str.split("^").str[1])


def load_cells() -> dict[str, pd.DataFrame]:
    tables = {}
    usecols = ["ID", "project", "log2FoldChange", "padj"]
    for source_cell, cell in CELLS.items():
        path = RAW / f"RESTscreen_derived_{source_cell}_results.run1.txt.gz"
        if not path.is_file():
            raise FileNotFoundError(path)
        tables[cell] = pd.read_csv(path, sep="\t", usecols=usecols, low_memory=False)
    return tables


def report_unions(tables: dict[str, pd.DataFrame]) -> None:
    print()
    print(
        "Observed union, using the audit rule on the cached run1 tables: "
        f"project match, log2FoldChange < 0, padj <= {FDR}, element ID after '^'."
    )
    for project, expected in EXPECTED_REPRESSORS.items():
        per_cell = {cell: called_ids(frame, project) for cell, frame in tables.items()}
        union: set[str] = set()
        for ids in per_cell.values():
            union |= ids
        print()
        print(
            f"{project}: observed union {len(union):,} ; "
            f"published constant {expected:,} ; "
            f"shortfall {expected - len(union):,}"
        )
        print(
            f"  {'cell':10s} {'called':>8s} {'only this cell':>14s} "
            f"{'also other cells':>17s} {'share of union':>15s}"
        )
        for cell, ids in per_cell.items():
            others: set[str] = set()
            for other, other_ids in per_cell.items():
                if other != cell:
                    others |= other_ids
            exclusive = ids - others
            shared = ids & others
            share = len(ids) / len(union) if union else float("nan")
            print(
                f"  {cell:10s} {len(ids):8,d} {len(exclusive):14,d} "
                f"{len(shared):17,d} {share:15.3f}"
            )


def report_overlap(tables: dict[str, pd.DataFrame]) -> None:
    """The published 2,657 is a count, not an ID list, in this cache."""
    print()
    print("Overlap with the published 2,657 motif elements")
    local_candidates = [
        path.relative_to(ROOT).as_posix()
        for path in RAW.iterdir()
        if path.is_file() and path.suffix not in {".gz", ".md", ".json"}
    ]
    print(f"  non-table files in the local scoring_validation cache: {local_candidates or 'none'}")
    print(
        "  No file here is a list of the published 2,657 motif repressor IDs. "
        "ref_all_fimo.txt is motif scores, not repression calls. "
        "The overlap of that published set with our input therefore cannot be counted."
    )
    motif_input: set[str] = set()
    nomotif_input: set[str] = set()
    for frame in tables.values():
        motif_input |= project_ids(frame, "motif")
        nomotif_input |= project_ids(frame, "noMotif")
    both = motif_input & nomotif_input
    print(f"  distinct motif element IDs in the four run1 tables: {len(motif_input):,}")
    print(f"  distinct noMotif element IDs in the four run1 tables: {len(nomotif_input):,}")
    print(f"  element IDs carrying both project labels: {len(both):,}")
    print(
        "  Our observed motif-union IDs are motif by the filter that built the union. "
        "That does not say how many of the published 2,657 IDs are absent from these "
        "tables or labeled noMotif."
    )


def main() -> int:
    report_directory(list_processed_data())
    report_readme()
    report_unions(load_cells())
    report_overlap(load_cells())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
