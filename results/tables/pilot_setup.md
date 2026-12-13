# Week 2 pilot setup

## Genome gate

Required assembly for pilot selection, BED writing, and regression: hg38 only. The mouse lift separately requires hg38 and mm39; the full multi-species step requires hg38 and all five targets. Unrequired genomes are not inspected. Counts and totals include all sequences in UCSC's published .chrom.sizes, including alternate/unplaced sequences. Exact per-contig equality and whole-file publisher MD5 are also required.

| Assembly | File bytes | Observed sequences | UCSC sequences | Observed bases | UCSC bases | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| hg38 | 835,393,456 | 455 | 455 | 3,209,286,105 | 3,209,286,105 | PASS |

## Integrity details

### hg38

Published sizes: https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes
Observed MD5: `dcc3ea27079aa6dc3f9deccd7275e0f8`; expected: `dcc3ea27079aa6dc3f9deccd7275e0f8`.

- PASS: nonzero, stable file; contigs and publisher MD5 match.

## Pilot and regression

Configured chromosome: **chr8**. Chosen by the project request for a single-chromosome pilot before scaling; only canonical project='motif' elements qualify. Contrast elements are excluded.

Pilot count: **390**; expected roughly 300–400; allowed 150–600.
Width distribution: {200: 390}; expected 200 bp.
Random sample: 10 elements, fixed seed 20261108; exact oriented sequence equality required, with -noMask.

| Element | hg38 interval | Strand | Extracted bp | Exact match |
| --- | --- | --- | ---: | --- |
| REST_chr8:1029550-1029750_Ref | chr8:1079550-1079750 | + | 200 | PASS |
| REST_chr8:40686414-40686614_Ref | chr8:40828895-40829095 | + | 200 | PASS |
| REST_chr8:62408827-62409027_Ref | chr8:61496268-61496468 | + | 200 | PASS |
| REST_chr8:67090452-67090652_Ref | chr8:66178217-66178417 | + | 200 | PASS |
| REST_chr8:91916014-91916214_Ref | chr8:90903786-90903986 | + | 200 | PASS |
| REST_chr8:101519228-101519428_Ref | chr8:100507000-100507200 | + | 200 | PASS |
| REST_chr8:103540914-103541114_Ref | chr8:102528686-102528886 | + | 200 | PASS |
| REST_chr8:130330075-130330275_Ref | chr8:129317829-129318029 | + | 200 | PASS |
| REST_chr8:130697848-130698048_Ref | chr8:129685602-129685802 | + | 200 | PASS |
| REST_chr8:142726208-142726408_Ref | chr8:141716031-141716231 | + | 200 | PASS |

Regression: **10/10** exact matches. Pilot BED: **published**.

## Reproduction

Run `make pilot` offline with a verified hg38 genome. Use `python -m src.pilot --fetch-metadata` only to acquire missing small UCSC metadata and twoBitInfo. This pipeline never downloads/repairs a genome or changes hg19 data. Fixed sample seed, stable sorting, and absence of report timestamps make output identical for identical inputs/tools. An actively changing download is not a stable input.
