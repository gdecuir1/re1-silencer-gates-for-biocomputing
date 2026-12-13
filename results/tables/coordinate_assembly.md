# Coordinate assembly evidence

Generated UTC: 2026-11-03T15:58:05+00:00

## Assembly discrimination

Exact full-200-bp sequence equality, allowing either orientation; no liftover, alignment tolerance, FIMO cutoff, or expression filtering.

| Candidate | Tested | Exact original-coordinate matches | Start −1 | Start +1 |
| --- | ---: | ---: | ---: | ---: |
| hg19 | 47 | 47 | 0 | 0 |
| hg38 | 47 | 10 | 1 | 0 |

The tested native intervals support **hg19**.

This is empirical assembly discrimination for the sampled native intervals, not a claim that every record or variant in the study was validated.

## Source and population checks

Table S2: [Table_S2_publisher.zip](https://ars.els-cdn.com/content/image/1-s2.0-S2666979X22001926-mmc3.zip); local MD5 `74baa0e59cef1f6af284620edd9af9b0`.
GEO archive local MD5: `6fb66e9dac40962ffc5b8bc955dd96cc`.

| Project | GEO elements | Expected | Direct sequence-name matches | Unmatched |
| --- | ---: | ---: | ---: | ---: |
| motif | 8436 | 8436 | 5362 | 3074 |
| noMotif | 4430 | 4430 | 4430 | 0 |

Observed sequence-length distribution for direct matches: {200: 9792}.
Unmatched names are not repaired, imputed, or counted as reference mismatches.

| GEO table | Native intervals | Coordinates identical across cell types |
| --- | ---: | --- |
| GSM5861611_MPRAduo_counts_WGREST_GM12878.txt.gz | 12866 | True |
| GSM5861612_MPRAduo_counts_WGREST_HepG2.txt.gz | 12866 | True |
| GSM5861613_MPRAduo_counts_WGREST_K562.txt.gz | 12866 | True |
| GSM5861614_MPRAduo_counts_WGREST_SKNSH.txt.gz | 12866 | True |

## Deterministic sample and individual observations

One directly name-matched sequence per available project/chromosome group, chosen by ascending genomic start and then ID, before querying references. Table S2 is restricted to library WG_REST to avoid cross-library duplicate names. Identical enhancer-context metadata are deduplicated without using activity values.

| Element | Project | Candidate | Original | Start −1 | Start +1 |
| --- | --- | --- | --- | --- | --- |
| REST_chr1:1235904-1236104_Ref | motif | hg19 | + | none | none |
| REST_chr1:1235904-1236104_Ref | motif | hg38 | none | none | none |
| REST_chr10:329878-330078_Ref | motif | hg19 | + | none | none |
| REST_chr10:329878-330078_Ref | motif | hg38 | none | none | none |
| REST_chr11:280225-280425_Ref | motif | hg19 | + | none | none |
| REST_chr11:280225-280425_Ref | motif | hg38 | + | none | none |
| REST_chr12:176238-176438_Ref | motif | hg19 | + | none | none |
| REST_chr12:176238-176438_Ref | motif | hg38 | none | none | none |
| REST_chr13:21635563-21635763_Ref | motif | hg19 | + | none | none |
| REST_chr13:21635563-21635763_Ref | motif | hg38 | none | none | none |
| REST_chr14:20937584-20937784_Ref | motif | hg19 | + | none | none |
| REST_chr14:20937584-20937784_Ref | motif | hg38 | none | none | none |
| REST_chr15:23172925-23173125_Ref | motif | hg19 | + | none | none |
| REST_chr15:23172925-23173125_Ref | motif | hg38 | none | none | none |
| REST_chr16:750546-750746_Ref | motif | hg19 | + | none | none |
| REST_chr16:750546-750746_Ref | motif | hg38 | none | none | none |
| REST_chr17:43639-43839_Ref | motif | hg19 | + | none | none |
| REST_chr17:43639-43839_Ref | motif | hg38 | none | none | none |
| REST_chr18:158526-158726_Ref | motif | hg19 | + | none | none |
| REST_chr18:158526-158726_Ref | motif | hg38 | + | none | none |
| REST_chr19:482603-482803_Ref | motif | hg19 | + | none | none |
| REST_chr19:482603-482803_Ref | motif | hg38 | + | none | none |
| REST_chr2:423529-423729_Ref | motif | hg19 | + | none | none |
| REST_chr2:423529-423729_Ref | motif | hg38 | + | none | none |
| REST_chr20:352448-352648_Ref | motif | hg19 | + | none | none |
| REST_chr20:352448-352648_Ref | motif | hg38 | none | none | none |
| REST_chr21:15219148-15219348_Ref | motif | hg19 | + | none | none |
| REST_chr21:15219148-15219348_Ref | motif | hg38 | none | none | none |
| REST_chr22:17601304-17601504_Ref | motif | hg19 | + | none | none |
| REST_chr22:17601304-17601504_Ref | motif | hg38 | none | none | none |
| REST_chr3:174152-174352_Ref | motif | hg19 | + | none | none |
| REST_chr3:174152-174352_Ref | motif | hg38 | none | none | none |
| REST_chr4:569087-569287_Ref | motif | hg19 | + | none | none |
| REST_chr4:569087-569287_Ref | motif | hg38 | none | none | none |
| REST_chr5:57200-57400_Ref | motif | hg19 | + | none | none |
| REST_chr5:57200-57400_Ref | motif | hg38 | none | none | none |
| REST_chr6:1268735-1268935_Ref | motif | hg19 | + | none | none |
| REST_chr6:1268735-1268935_Ref | motif | hg38 | none | none | none |
| REST_chr7:577757-577957_Ref | motif | hg19 | + | none | none |
| REST_chr7:577757-577957_Ref | motif | hg38 | none | none | none |
| REST_chr8:529819-530019_Ref | motif | hg19 | + | none | none |
| REST_chr8:529819-530019_Ref | motif | hg38 | none | none | none |
| REST_chr9:228805-229005_Ref | motif | hg19 | + | none | none |
| REST_chr9:228805-229005_Ref | motif | hg38 | + | none | none |
| REST_chrX:2527391-2527591_Ref | motif | hg19 | + | none | none |
| REST_chrX:2527391-2527591_Ref | motif | hg38 | none | none | none |
| REST_chrY:16343682-16343882_Ref | motif | hg19 | + | none | none |
| REST_chrY:16343682-16343882_Ref | motif | hg38 | none | none | none |
| REST_chr1:956518-956718_nm | noMotif | hg19 | + | none | none |
| REST_chr1:956518-956718_nm | noMotif | hg38 | none | none | none |
| REST_chr10:120010-120210_nm | noMotif | hg19 | + | none | none |
| REST_chr10:120010-120210_nm | noMotif | hg38 | none | none | none |
| REST_chr11:748185-748385_nm | noMotif | hg19 | + | none | none |
| REST_chr11:748185-748385_nm | noMotif | hg38 | + | none | none |
| REST_chr12:84664-84864_nm | noMotif | hg19 | + | none | none |
| REST_chr12:84664-84864_nm | noMotif | hg38 | none | none | none |
| REST_chr13:21127572-21127772_nm | noMotif | hg19 | + | none | none |
| REST_chr13:21127572-21127772_nm | noMotif | hg38 | none | none | none |
| REST_chr14:21100303-21100503_nm | noMotif | hg19 | + | none | none |
| REST_chr14:21100303-21100503_nm | noMotif | hg38 | none | none | none |
| REST_chr15:25123369-25123569_nm | noMotif | hg19 | + | none | none |
| REST_chr15:25123369-25123569_nm | noMotif | hg38 | none | none | none |
| REST_chr16:962795-962995_nm | noMotif | hg19 | + | none | none |
| REST_chr16:962795-962995_nm | noMotif | hg38 | none | none | none |
| REST_chr17:465147-465347_nm | noMotif | hg19 | + | none | none |
| REST_chr17:465147-465347_nm | noMotif | hg38 | none | none | none |
| REST_chr18:961863-962063_nm | noMotif | hg19 | + | none | none |
| REST_chr18:961863-962063_nm | noMotif | hg38 | none | + | none |
| REST_chr19:277634-277834_nm | noMotif | hg19 | + | none | none |
| REST_chr19:277634-277834_nm | noMotif | hg38 | + | none | none |
| REST_chr2:529492-529692_nm | noMotif | hg19 | + | none | none |
| REST_chr2:529492-529692_nm | noMotif | hg38 | + | none | none |
| REST_chr20:279155-279355_nm | noMotif | hg19 | + | none | none |
| REST_chr20:279155-279355_nm | noMotif | hg38 | none | none | none |
| REST_chr21:9857746-9857946_nm | noMotif | hg19 | + | none | none |
| REST_chr21:9857746-9857946_nm | noMotif | hg38 | none | none | none |
| REST_chr22:18958111-18958311_nm | noMotif | hg19 | + | none | none |
| REST_chr22:18958111-18958311_nm | noMotif | hg38 | none | none | none |
| REST_chr3:2345345-2345545_nm | noMotif | hg19 | + | none | none |
| REST_chr3:2345345-2345545_nm | noMotif | hg38 | none | none | none |
| REST_chr4:467787-467987_nm | noMotif | hg19 | + | none | none |
| REST_chr4:467787-467987_nm | noMotif | hg38 | none | none | none |
| REST_chr5:400025-400225_nm | noMotif | hg19 | + | none | none |
| REST_chr5:400025-400225_nm | noMotif | hg38 | none | none | none |
| REST_chr6:209814-210014_nm | noMotif | hg19 | + | none | none |
| REST_chr6:209814-210014_nm | noMotif | hg38 | + | none | none |
| REST_chr7:3018103-3018303_nm | noMotif | hg19 | + | none | none |
| REST_chr7:3018103-3018303_nm | noMotif | hg38 | none | none | none |
| REST_chr8:6522856-6523056_nm | noMotif | hg19 | + | none | none |
| REST_chr8:6522856-6523056_nm | noMotif | hg38 | none | none | none |
| REST_chr9:2015275-2015475_nm | noMotif | hg19 | + | none | none |
| REST_chr9:2015275-2015475_nm | noMotif | hg38 | + | none | none |
| REST_chrX:1368281-1368481_nm | noMotif | hg19 | + | none | none |
| REST_chrX:1368281-1368481_nm | noMotif | hg38 | none | none | none |

`+`/`-` denote exact forward/reverse-complement equality; `none` means no exact 200 bp match. Coordinates in the CSV remain the unchanged GEO values.

## Reproduction and limits

Run `python -m src.assembly_check` for an offline replay. Use `--fetch` only to obtain missing small evidence files. All UCSC responses are cached with URL, UTC timestamp, byte count, and local MD5 in data/README.md. No whole genomes are downloaded. The comparison CSV records query URLs and hashes.

The queried UCSC intervals include one diagnostic flanking base at each end (202 bp total). The original extraction uses zero-based, half-open [start, end). See [UCSC API coordinate documentation](https://genome.ucsc.edu/goldenPath/help/api.html).

The PMC Table S2 endpoint returned an HTML browser challenge (1,817 bytes), not a ZIP. That failed response is retained as data/raw/assembly_check/mmc3.zip; the actual ZIP was obtained from the publisher URL above. The publisher article page returned HTTP 403 to the browsing tool; its supplement URL succeeded.
