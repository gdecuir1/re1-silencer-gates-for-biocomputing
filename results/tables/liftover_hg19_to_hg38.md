# hg19 to hg38 MPRA conversion and sequence verification

**Verified hg38 elements: 12,815 / 12,866.**

## Input, coordinate conventions, and sequence provenance

Source hg19; working build hg38. Coordinates are zero-based, half-open. The native motif and noMotif sets are kept separately; enhancer contexts and cell types share element coordinates and are not duplicate element records.

Input interval lengths, expected 200: {200: 12866}.
Library sequence lengths: {200: 12866}.
Core lengths after trimming: {200: 12866}.
Sequence joins: {'exact_name': 9792, 'explicit_alias': 3074}.
Explicit aliases are tokens inside Table S2's parenthesized, semicolon-separated oligo names; no coordinate-based guessing or reference-based sequence imputation.

## Exhaustive accounting

| Population | Input | lifted+verified | lifted+mismatch | failed-to-lift | Sum check |
| --- | ---: | ---: | ---: | ---: | --- |
| all | 12866 | 12815 | 47 | 4 | PASS |
| motif | 8436 | 8400 | 32 | 4 | PASS |
| noMotif | 4430 | 4415 | 15 | 0 | PASS |

Every input ID occurs exactly once in the audit. Only lifted+verified IDs are exported to data/processed/elements_hg38.csv.

## Mapping and sequence checks

Lifted interval length distribution (including failed sequence checks): {197: 1, 198: 2, 199: 5, 200: 12849, 201: 5}. Expected for verification: 200 bp.
Verified comparison orientations relative to extracted DNA: {'+': 12815}.
liftOver used its default minMatch=0.95; no -minMatch override or -multiple. Stop guard: mapping success below 95% stops publication. Observed mapping success: 99.9689%.
twoBitToFa used -noMask and BED6 strand. Library/core DNA was uppercased. Both extracted orientations were compared by exact full-length equality; N bases cannot pass. Exported sequence is the library core; exported strand describes that sequence relative to hg38, after accounting for extraction orientation.

| Mismatch type | Count |
| --- | ---: |
| length_differs | 13 |
| one_base_difference | 28 |
| multiple_base_differences | 6 |
| high_divergence_or_unrelated | 0 |
| ambiguous_bases | 0 |
| adapter_unresolved | 0 |

Equal-length failures: one base, 2–49 bases, or >=50/200 bases (high_divergence_or_unrelated). The last label is descriptive, not proof of unrelated ancestry. Length changes are never repaired. Detailed distances, positions, extracted DNA, and original coordinates are in the audit CSV.

| liftOver failure reason | Count |
| --- | ---: |
| Partially deleted in new | 2 |
| Deleted in new | 2 |

## Adapter handling

Adapter inference uses shared library flanks independently of hg38. Ambiguous flanks are not trimmed. Exactly 200 bp oligos require no trimming.

| Status | 5-prime stripped | 3-prime stripped | Count |
| --- | --- | --- | ---: |
| none_present | (none) | (none) | 12866 |

## Repeat-associated lift failure

Scanned 5,481,341 hg19 RepeatMasker rows. Inside means >=1 bp overlap between the original hg19 element and any RepeatMasker annotation, any strand. All classes (including simple/low-complexity repeats) count. Denominator: all input elements, including failures. Each element is counted once.

| Population | Repeat overlap | Input | Failed lift | Failure rate | Total excluded |
| --- | --- | ---: | ---: | ---: | ---: |
| all | inside | 4630 | 2 | 0.0432% | 25 |
| all | outside | 8236 | 2 | 0.0243% | 26 |
| motif | inside | 3033 | 2 | 0.0659% | 18 |
| motif | outside | 5403 | 2 | 0.0370% | 18 |
| noMotif | inside | 1597 | 0 | 0.0000% | 7 |
| noMotif | outside | 2833 | 0 | 0.0000% | 8 |

Inside minus outside failure rate: +0.0189 percentage points; risk ratio: 1.779. The absolute difference is **not large** under the predeclared descriptive rule of >= 5 percentage points. This is not evidence that evolutionary-class bias is absent: repeats are a proxy, not a primate-specific label; inspect both rates and exclusions.

## Reproduction and input identity

Run `make lift` with liftOver and twoBitToFa on PATH. This is offline. The report, BEDs, FASTA, audit CSV, and verified CSV are deterministic for identical inputs and executables. Download timestamps live only in data/README.md.

| Input/tool | MD5 |
| --- | --- |
| GEO_archive | `6fb66e9dac40962ffc5b8bc955dd96cc` |
| Table_S2 | `74baa0e59cef1f6af284620edd9af9b0` |
| hg19_RepeatMasker | `bfed7e64af68efec90b9d419d98a2379` |
| hg19_to_hg38_chain | `35887f73fe5e2231656504d1f6430900` |
| hg38_2bit | `dcc3ea27079aa6dc3f9deccd7275e0f8` |
| liftOver_executable | `c79f1284aa6fe73f5ad0fc2e863c53cd` |
| twoBitToFa_executable | `9c572df82c2312a4281466057af7430e` |

Commands (argv; no shell interpretation):

```text
["/opt/miniconda3/envs/re1-gates/bin/liftOver", "/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/processed/liftover_hg19_to_hg38/input.hg19.bed", "/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/raw/hg19ToHg38.over.chain.gz", "/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/processed/liftover_hg19_to_hg38/lifted.hg38.bed", "/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/processed/liftover_hg19_to_hg38/unmapped.hg19.bed"]
["/opt/miniconda3/envs/re1-gates/bin/twoBitToFa", "-bed=/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/processed/liftover_hg19_to_hg38/lifted.hg38.bed", "-noMask", "/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/raw/genomes/hg38.2bit", "/Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/processed/liftover_hg19_to_hg38/lifted.hg38.fa"]
```

[UCSC chain source](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) · [RepeatMasker schema](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/rmsk.sql) · [hg38 publisher checksums](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt)
