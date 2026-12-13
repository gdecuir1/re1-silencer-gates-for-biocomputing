> **Assembly follow-up (2026-11-03): resolved as hg19 for the native motif/noMotif sets.**
> Full published 200 bp oligos matched the original coordinates in hg19 for 47/47
> deterministic samples, versus 10/47 in hg38. See [coordinate_assembly.md](coordinate_assembly.md).
> The original Phase A findings below are preserved as the discovery-time record.

# Week 1 — Phase A discovery only

**Finding: GEO supplies processed construct-level activity together with genomic intervals for the canonical and no-motif sets. The coordinate assembly has not been established as hg38. Therefore (b), only raw counts/barcodes, is false; (a), verified hg38 coordinates plus activity, is not yet established.**

Stopped at the requested Phase A reporting gate. Phases B–D have not been built or run. This is a discovery report, not the six-check validation report, and no genome, chain, matrix, or publisher supplement has been downloaded.

Inspection timestamp (UTC): 2026-11-03T15:44:38+00:00.

## Complete GEO supplementary directory listing

Source: [GEO directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196171/suppl/); exact archive/member sizes are also in [filelist.txt](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196171/suppl/filelist.txt). Sizes below match downloaded local byte counts.

| File | Size (bytes) |
| --- | ---: |
| `GSE196171_RAW.tar` | 31,252,480 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 308,452 |
| `filelist.txt` | 596 |

The directory contains exactly these three files. Parent-directory and HHS policy links are navigation, not data files.

## Archive members

All six members were read directly from the downloaded archive. The sizes are the gzip member sizes, not decompressed table sizes.

| Member of GSE196171_RAW.tar | Size (bytes) |
| --- | ---: |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 1,282,800 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 1,511,379 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 7,144,960 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 7,125,969 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 7,086,099 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 7,094,836 |

## Full schema and row-count inspection

Parser: pandas 3.1.0, tab-separated, `low_memory=False`, default NA recognition. Row counts exclude the header. Dtypes are observed parser inferences, not declared source types. `str` is pandas string dtype. A float dtype can reflect integer-valued data with missing values. All-null noncanonical coordinate columns infer float64; they contain no usable coordinates. Benchmark coordinate columns include nonnumeric values and therefore infer string dtype.

| File | Rows | Columns |
| --- | ---: | ---: |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | 20 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | 20 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | 20 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | 20 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | 20 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | 20 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | 20 |

### GSE196171_nonCan_K562_results.run1.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `ID` | `str` | 4,975 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `SNP` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `chr` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `pos` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `ref_allele` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `alt_allele` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `allele` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `window` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `strand` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `project` | `str` | 4,975 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `haplotype` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `start` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `stop` | `float64` | 0 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `ctrl_mean` | `float64` | 4,509 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `exp_mean` | `float64` | 4,509 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `log2FoldChange` | `float64` | 4,509 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `lfcSE` | `float64` | 4,509 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `stat` | `float64` | 4,509 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `pvalue` | `float64` | 4,509 |
| `GSE196171_nonCan_K562_results.run1.txt.gz` | 4,975 | `padj` | `float64` | 4,509 |

### GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `id` | `str` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `library` | `str` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `enhancer` | `str` | 25,754 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `silencer` | `str` | 27,148 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `chromosome` | `str` | 14,551 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `start` | `str` | 14,551 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `end` | `str` | 14,551 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `project` | `str` | 27,148 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `cDNA_01` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `cDNA_02` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `cDNA_03` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `cDNA_04` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `plmd_01` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `plmd_02` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `plmd_03` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `plmd_04` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `plmean` | `float64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `PlasmidsBCsum` | `int64` | 27,169 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `log2FoldChange` | `float64` | 24,896 |
| `GSM5861606_MPRAduo_counts_benchmark_run1.txt.gz` | 27,169 | `lfcSE` | `float64` | 24,896 |

### GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `id` | `str` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `library` | `str` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `enhancer` | `str` | 25,754 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `silencer` | `str` | 27,148 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `chromosome` | `str` | 14,551 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `start` | `str` | 14,551 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `end` | `str` | 14,551 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `project` | `str` | 27,148 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `cDNA_01` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `cDNA_02` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `cDNA_03` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `cDNA_04` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `plmd_01` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `plmd_02` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `plmd_03` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `plmd_04` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `plmean` | `float64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `PlasmidsBCsum` | `int64` | 27,169 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `log2FoldChange` | `float64` | 24,896 |
| `GSM5861607_MPRAduo_counts_benchmark_run2.txt.gz` | 27,169 | `lfcSE` | `float64` | 24,896 |

### GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `id` | `str` | 139,325 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `celltype` | `str` | 139,325 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `enhancer` | `str` | 139,325 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `silencer` | `str` | 139,325 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `chromosome` | `str` | 135,295 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `start` | `float64` | 135,295 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `end` | `float64` | 93,660 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `project` | `str` | 139,325 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `GM12878_1` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `GM12878_2` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `GM12878_3` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `GM12878_4` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `plasmid_1` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `plasmid_2` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `plasmid_3` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `plasmid_4` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `PlasmidsBCsum` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `plmean` | `float64` | 135,529 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `log2FoldChange` | `float64` | 123,097 |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | 139,325 | `lfcSE` | `float64` | 123,097 |

### GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `id` | `str` | 139,325 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `celltype` | `str` | 139,325 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `enhancer` | `str` | 139,325 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `silencer` | `str` | 139,325 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `chromosome` | `str` | 135,295 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `start` | `float64` | 135,295 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `end` | `float64` | 93,660 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `project` | `str` | 139,325 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `HepG2_1` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `HepG2_2` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `HepG2_3` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `HepG2_4` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `plasmid_1` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `plasmid_2` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `plasmid_3` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `plasmid_4` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `PlasmidsBCsum` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `plmean` | `float64` | 135,529 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `log2FoldChange` | `float64` | 123,097 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | 139,325 | `lfcSE` | `float64` | 123,097 |

### GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `id` | `str` | 139,325 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `celltype` | `str` | 139,325 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `enhancer` | `str` | 139,325 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `silencer` | `str` | 139,325 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `chromosome` | `str` | 135,295 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `start` | `float64` | 135,295 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `end` | `float64` | 93,660 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `project` | `str` | 139,325 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `K562_1` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `K562_2` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `K562_3` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `K562_4` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `plasmid_1` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `plasmid_2` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `plasmid_3` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `plasmid_4` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `PlasmidsBCsum` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `plmean` | `float64` | 135,529 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `log2FoldChange` | `float64` | 123,097 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | 139,325 | `lfcSE` | `float64` | 123,097 |

### GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz

| File | Rows | Column (original order) | Observed dtype | Nonmissing rows |
| --- | ---: | --- | --- | ---: |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `id` | `str` | 139,325 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `celltype` | `str` | 139,325 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `enhancer` | `str` | 139,325 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `silencer` | `str` | 139,325 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `chromosome` | `str` | 135,295 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `start` | `float64` | 135,295 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `end` | `float64` | 93,660 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `project` | `str` | 139,325 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `SK.N.SH_1` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `SK.N.SH_2` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `SK.N.SH_3` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `SK.N.SH_4` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `plasmid_1` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `plasmid_2` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `plasmid_3` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `plasmid_4` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `PlasmidsBCsum` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `plmean` | `float64` | 135,529 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `log2FoldChange` | `float64` | 123,097 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | 139,325 | `lfcSE` | `float64` | 123,097 |

## What the WGREST files actually contain

`id` identifies an enhancer/silencer construct; `silencer` identifies the candidate element. The canonical subset is the exact project value `motif`, not values such as `motif,maf1`. The contrast subset is exactly `noMotif`. Each element appears with En02, En09, En11, En19, and En21. No enhancer has been selected or averaged.

| File | Cell label in file | Canonical rows | Unique canonical elements | Canonical rows with activity | Unique no-motif elements | No-motif rows |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz` | `GM12878` | 42,180 | 8,436 | 37,256 | 4,430 | 22,150 |
| `GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz` | `HepG2` | 42,180 | 8,436 | 37,256 | 4,430 | 22,150 |
| `GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz` | `K562` | 42,180 | 8,436 | 37,256 | 4,430 | 22,150 |
| `GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz` | `SK.N.SH` | 42,180 | 8,436 | 37,256 | 4,430 | 22,150 |

For each of the four tables, all 42,180 canonical rows and all 22,150 no-motif rows have chromosome/start/end values, and every such interval has `end - start = 200`. The cell label for SK-N-SH is literally `SK.N.SH`. The source supplies `log2FoldChange` and `lfcSE` in addition to count columns, but these WGREST tables have no `padj`, binary repression-call, sequence, or strand column. Some activity values are missing. This is not yet the scaffold loader's one-complete-row-per-element/cell schema.

The separate noncanonical K562 results file has 4,975 rows, of which 4,509 have nonmissing log2FoldChange. Its chr, start, and stop columns are entirely missing. It is not the canonical 8,436-element table.

## Assembly evidence and unresolved gate

The GEO series metadata and the inspected GM12878 sample metadata do not identify the interval assembly. No hg38/hg19/GRCh assembly declaration was found in the article text or the author README and three analysis notebooks inspected for this question. The variable name `all_38_res` in the README is not sufficient provenance to certify the coordinates.

- [GEO series metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196171&targ=self&form=text&view=full)
- [GEO sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5861611&targ=self&form=text&view=full)
- [Primary article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903721/)
- [Author README](https://github.com/tewhey-lab/duoREST/blob/main/README.md)
- [Author analysis notebooks](https://github.com/tewhey-lab/duoREST/tree/main/figure_generation)

GEO sample prose describes barcode-count tables, but direct inspection shows additional construct-level activity and interval columns. File content, rather than that generic description, supports the finding above.

No coordinate conversion, schema mapping, repression-sign correction, or enhancer aggregation has been attempted. Genome build, coordinate origin/orientation, activity interpretation, and repression labels remain to be verified before downstream processing.

## Fetch and inspection diagnostics

- The web browsing tool could not access the FTP-hosted HTTPS directory: `URL ... is not accessible via this tool.` The GEO HTML page initially returned a browser/reCAPTCHA check.
- The first sandbox curl request failed: `curl: (6) Could not resolve host: ftp.ncbi.nlm.nih.gov`. Retrying outside the sandbox succeeded.
- An initial diagnostic attempted arithmetic on the benchmark table's string coordinate columns and raised `TypeError: unsupported operand type(s) for -: str and str`. The completed inspection preserves the inferred dtypes and separately uses numeric parsing only for coordinate completeness/span summaries. Source files were not modified.

## Download provenance

Each completed download automatically appended a row to data/README.md with its URL, UTC completion time, actual byte count, and locally computed MD5. Existing rows were preserved. The publisher did not supply an MD5 in the inspected directory/inventory, so no upstream MD5 match is claimed.

Local discovery artifacts are the archive, noncanonical table, filelist, directory HTML snapshot, and series metadata snapshot. Archive members were not extracted. No file above 100 MB was downloaded.
