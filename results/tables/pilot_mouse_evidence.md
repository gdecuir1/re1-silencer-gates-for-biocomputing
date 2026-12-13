# Corrected mouse pilot: source motif and alignment evidence

All **390** elements retained. Intended motif: zero-based inclusive (90, 110); source-study FIMO positions 91–111 are one-based. Shared matrix MA0138.2; threshold ≥20.86.

## Current comparison calls

| comparison | elements |
| --- | --- |
| HUMAN_WEAK | 289 |
| SOURCE_UNSCORABLE | 0 |
| UNRESOLVED | 63 |
| RETAINED_CANDIDATE | 20 |
| NONRETENTION_CANDIDATE | 18 |

HUMAN_WEAK means a below-threshold human canonical site, not missing DNA. UNRESOLVED retains uncertain correspondence or scoring. Retention/nonretention are candidate sequence comparisons, not demonstrated REST binding or evolutionary loss. A human-positive/mouse-negative pair cannot establish the ancestral state.

## Mapping and raw mouse scans

| mapping_call | below_threshold | present | unscored |
| --- | --- | --- | --- |
| ABSENT | 0 | 0 | 157 |
| MAPPED | 189 | 30 | 0 |
| UNDETERMINED | 0 | 0 | 14 |

The raw FIMO table's `absent` means only below threshold in the scanned region. Use this table's comparison_status, eligibility and evidence fields for contrasts; do not use raw ABSENT/absent labels as a loss variable.

## Human starting sites

| status | core | window | element |
| --- | --- | --- | --- |
| below_threshold | 289 | 280 | 272 |
| present | 101 | 110 | 118 |

The exact 21 bp canonical core controls eligibility. The separate 101 bp window and full 200 bp scans expose nearby motifs without substituting them for the intended site. All human sequences were freshly extracted and matched exactly to the verified source library. Five published plus/minus/weak/borderline reference sites independently check coordinates, motif bases and score scale.

## Alignment evidence

| alignment_status | elements |
| --- | --- |
| NO_MOTIF_CORRESPONDENCE | 148 |
| DISRUPTED_MOTIF | 112 |
| INTACT_MOTIF | 107 |
| SINGLE_TRACK_ONLY | 14 |
| REGIONAL_ANCHORS_ONLY | 9 |

Among 189 MAPPED window negatives, 160 have weak human cores; 18 pass the direct comparison gates. The remaining rows retain their explicit reasons.

INTACT_MOTIF requires a unique chain reproducing the motif mapping, the same chain for the element, all 21 human motif bases aligned and no extra target bases between them. Source bases missing from the alignment, target insertions, block counts, terminal trimming and chain IDs are retained. DISRUPTED_MOTIF does not mean technical failure: indel-mediated disruption can be real biology and needs review before entering a high-confidence contrast.

## Flank rescue

Regional rescue is recomputed from the corrected neither-track-lifted cohort. REGION_MOTIF_PRESENT / REGION_BELOW_THRESHOLD describe regional scans; neither certifies correspondence of the original motif. Accepted anchor pairs still receive chain-consistency and inner-edge-trimming diagnostics here. They remain unresolved at the motif level; NO_SYNTENY is never a loss. See pilot_mouse_rescue.md for both whole-gap and midpoint scans and all three flank sizes.

## Downstream contract

ortholog_state is an explicit conservative adapter to classify.py: retained and lifted_no_motif occur only for eligible direct comparisons; weak/unscorable human sites and unresolved mapped/regional evidence become lifted_unscorable; missing motif correspondence becomes failed_lift for strong human sites. Always retain human_core_status and comparison_reason to distinguish these exclusions. Weak human sites remain available for repression modeling; exclusion applies to the strong-human comparative contrast, not to the entire research dataset.

## Prior run comparison

| call | ABSENT | MAPPED | UNDETERMINED |
| --- | --- | --- | --- |
| ABSENT | 157 | 0 | 1 |
| MAPPED | 0 | 217 | 0 |
| UNDETERMINED | 0 | 2 | 13 |

The preserved baseline and its SHA-256 manifest are in results/archive/pilot_before_motif_coordinate_fix_20261111_45402c8. comparison_to_previous.csv records every old/new raw call and new evidence-aware call.

## Reproduction

Run `make pilot-validate` to rebuild the pilot, both lift tracks, baseline FIMO, flank rescue and this evidence layer. No downloads are performed. Outputs are in data/processed/pilot_mouse_evidence/: calls.csv (all elements), human_scores.csv, mouse_core_scores.csv, alignment_blocks.csv, reference_check.csv and input hashes. `python -m src.pilot_evidence --check` detects stale inputs or altered published evidence. Raw and final calls are kept separately. Missing hits keep missing scores.
