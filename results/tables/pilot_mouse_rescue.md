# Flank-region evidence: hg38 → mm39

**157 neither-track-lifted elements in the corrected cohort; 9 valid anchor pairs at F=500 bp.** These are regional motif measurements, not confirmed losses or proven corresponding motifs.

## Baseline mouse FIMO

219 MAPPED windows: 30 present, 189 below threshold, 0 no-hit; 171 other rows unscored. Actual mapped window lengths 91–127 bp (lifted motif ±40 bp, nominally 101 bp).

## Measured flank sweep

| flank_bp | input_count | valid_pairs | median_gap_bp | min_gap_bp | max_gap_bp |
| --- | --- | --- | --- | --- | --- |
| 500 | 157 | 9 | 377.0 | 66 | 1882 |
| 1000 | 157 | 4 | 123.0 | 49 | 1882 |
| 2000 | 157 | 4 | 6.0 | 6 | 1882 |

Coverage-based recommendation F=500 bp; selected F=500 bp, config.RESCUE_FLANK_BP=500. Choose the smallest flank on a tie. Adjacent flanks retain fixed source inner edges; increasing length does not necessarily widen the target gap or improve coverage. Sweep medians refer to different accepted subsets and are not a paired width comparison.

Both flanks use configured minMatch=0.5. Acceptance requires one returned mapping per flank, same target chromosome and orientation, preserved order including inversions, and a nonnegative gap ≤10,000 bp. The maximum is an operational guard, not a biological cutoff. The full human element is excluded from both source flanks. Coordinates are zero-based half-open. Source boundaries are rejected rather than shortened.

## First-failure reasons

| first_failure | 500 | 1000 | 2000 |
| --- | --- | --- | --- |
| source_flank_out_of_bounds | 0 | 0 | 0 |
| both_flanks_unmapped | 118 | 108 | 103 |
| left_flank_unmapped | 12 | 18 | 25 |
| right_flank_unmapped | 18 | 27 | 25 |
| different_target_chromosomes | 0 | 0 | 0 |
| different_target_orientations | 0 | 0 | 0 |
| order_not_preserved | 0 | 0 | 0 |
| negative_gap | 0 | 0 | 0 |
| gap_too_large | 0 | 0 | 0 |
| target_out_of_bounds | 0 | 0 | 0 |

These mutually exclusive reasons partition rejected pairs. The flank CSVs also retain raw liftOver reasons. No failure is automatically biological absence.

## Regional results

| regional_result | whole | center |
| --- | --- | --- |
| REGION_MOTIF_PRESENT | 1 | 0 |
| REGION_BELOW_THRESHOLD | 8 | 9 |
| NO_SYNTENY | 148 | 148 |

Both columns sum to 157, asserted against the actual input cohort. The old RESCUED / ABSENT_CONFIRMED terminology is replaced: a hit in a region does not establish correspondence to the original human motif, and a negative scan does not establish evolutionary loss.

**1/9 anchored regional calls change** between whole gap and midpoint; 1/1 of any-positive regions. **The positive regional rate is search-space dependent.** Carry both scans; do not treat the whole-gap rate as directly comparable to MAPPED windows.

Both scans reuse motifs.score_sequences, MA0138.2, both strands, FIMO --text --thresh 1, the same deterministic best-hit logic, and score ≥20.86. No new multiple-testing adjustment is introduced. Subthreshold raw scores remain available. Unknown/unscorable negative DNA stops publication.

Midpoint windows are exactly 101 bp; 1 extend into anchors because the gap is shorter. They are explicitly flagged. No chromosome-end clipping is allowed. Sub-21 bp whole gaps cannot contain this complete motif; their scores stay missing with shorter_than_motif basis.

## Width strata

| gap_bp | n | whole_present | whole_below_threshold | center_present | center_below_threshold | changed |
| --- | --- | --- | --- | --- | --- | --- |
| 0–100 | 1 | 0 | 1 | 0 | 1 | 0 |
| 101–200 | 2 | 0 | 2 | 0 | 2 | 0 |
| 201–500 | 2 | 0 | 2 | 0 | 2 | 0 |
| 501–1000 | 3 | 0 | 3 | 0 | 3 | 0 |
| 1001–10000 | 1 | 1 | 0 | 0 | 1 | 1 |

## Every accepted region

| element_id | gap_chrom | gap_start | gap_end | gap_strand | gap_width | whole_score | whole_status | center_score | center_status | center_extends_outside_gap |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| REST_chr8:110698341-110698541_Ref | chr15 | 44643885 | 44645767 | + | 1882 | 23.5204 | present | -10.6735 | absent | False |
| REST_chr8:129820707-129820907_Ref | chr15 | 62784302 | 62785244 | + | 942 | 7.69388 | absent | -11.0408 | absent | False |
| REST_chr8:141056199-141056399_Ref | chr15 | 72647285 | 72647973 | + | 688 | -1.65306 | absent | -4.76531 | absent | False |
| REST_chr8:141056249-141056449_Ref | chr15 | 72647285 | 72648006 | + | 721 | -1.65306 | absent | -3.07143 | absent | False |
| REST_chr8:27844500-27844700_Ref | chr14 | 65908349 | 65908504 | - | 155 | 0.72449 | absent | 0.72449 | absent | False |
| REST_chr8:66629615-66629815_Ref | chr3 | 19279925 | 19280105 | + | 180 | -10.7857 | absent | -10.7857 | absent | False |
| REST_chr8:6684169-6684369_Ref | chr8 | 18993399 | 18993776 | + | 377 | -1.66327 | absent | -6.78571 | absent | False |
| REST_chr8:6684181-6684381_Ref | chr8 | 18993411 | 18993776 | + | 365 | -1.66327 | absent | -6.78571 | absent | False |
| REST_chr8:98788679-98788879_Ref | chr15 | 34238800 | 34238866 | + | 66 | -8.70408 | absent | -8.70408 | absent | True |

## Downstream contract

| regional_result | ortholog_state |
| --- | --- |
| REGION_MOTIF_PRESENT | lifted_unscorable |
| REGION_BELOW_THRESHOLD | lifted_unscorable |
| NO_SYNTENY | failed_lift |

Both accepted regional states map conservatively to lifted_unscorable: motif correspondence is unresolved. NO_SYNTENY maps to failed_lift, never lifted_no_motif. The complete pilot evidence layer additionally checks human canonical-site strength, chain consistency and anchor inner-edge trimming for all accepted regions. Use its comparison_status and eligibility columns for human-to-target contrasts; weak human sites are retained separately. No REST binding or evolutionary direction is inferred.

## Files and reproduction

data/processed/pilot_mouse_rescue/rescue.resolved.csv retains every input ID. data/processed/pilot_mouse_rescue/rescue.flank{500,1000,2000}.csv and data/processed/pilot_mouse_rescue/rescue.sweep.csv preserve geometry; data/processed/pilot_mouse_rescue/rescue.work/ holds BEDs, lifts, FASTAs and logs. The generic CLI accepts assembly, chain, genome and output prefix. make pilot-rescue refreshes this stage; make pilot-validate refreshes all upstream stages and the final human/target evidence layer. No downloads are performed.

| input_or_tool | MD5 |
| --- | --- |
| data/processed/pilot_mouse/orthologs.mm39.csv | 9b3341227493984ab6aef42efa574800 |
| /Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/processed/elements_hg38.csv | ea9e93a9c9a831cac9c134ee9cfb3474 |
| data/raw/chains/hg38ToMm39.over.chain.gz | 5256809040d3ac932a53d16c7b3979b6 |
| data/raw/genomes/mm39.2bit | db2e9ace19fb84697ff1c5a4c709599d |
| /Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/raw/MA0138.2.meme | 4de4483fff043233a0f077d2731d7275 |
| data/processed/pilot_mouse/fimo_scores.csv | 3c4515c1b7e4cfe93a3e0af248dbc430 |
| results/tables/pilot_mouse_fimo.md | 01de6b7dbe60a2cac18a89ef39929ac5 |
| /Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/raw/genomes/verification/hg38.chrom.sizes | c42e9f75fff906c6a7143cb2fac86602 |
| /Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/raw/genomes/verification/mm39.chrom.sizes | 967c609a714df35c86a4f52ac85db377 |
| /Users/gabrielledecuir/Desktop/Comparative Genomics/Project/re1-silencer-gates-for-biocomputing/data/raw/genomes/verification/mm39.md5sum.txt | 43249e4950c03c6b59bb8ef4d9ec7842 |
| tool:/opt/miniconda3/envs/re1-gates/bin/liftOver | c79f1284aa6fe73f5ad0fc2e863c53cd |
| tool:/opt/miniconda3/envs/re1-gates/bin/twoBitInfo | bada655f15d79ce3ec4389027ee68aea |
| tool:/opt/miniconda3/envs/re1-gates/bin/twoBitToFa | 9c572df82c2312a4281466057af7430e |
| tool:/opt/miniconda3/envs/re1-gates/bin/fimo | 5441af6e2a9e55afb0dd046cbfd6e373 |
