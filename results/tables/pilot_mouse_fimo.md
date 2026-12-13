# Mouse pilot FIMO scores

**Raw scan measurements, not evolutionary-loss calls.** See [the evidence report](pilot_mouse_evidence.md) for human-site strength, chain-block quality and comparison eligibility. A successful lift and a below-threshold score alone do not establish motif loss.

## Scoring contract

Input: **390** pilot elements from `orthologs.mm39.csv`. Only **MAPPED** elements are scanned. The scan is the lifted mm39 motif interval expanded by **40 bp** on each genomic side, clipped at a chromosome end when the flank does not fit. The full extracted element sequence is not scanned.

Matrix: `MA0138.2` at `MA0138.2.meme`. A best hit with score **>= 20.86** is **present**. A hit below that threshold is **absent**. No hit is **no_hit**, not a score of zero. UNDETERMINED and ABSENT stay **unscored**. FIMO is run with `--text --thresh 1` so a weak best score is kept, and the retained hit is the maximum score.

Window coordinates are zero-based and half-open. FIMO start/stop are one-based and inclusive on the strand-oriented window. `hit_start`/`hit_end` convert that hit back to a genomic half-open interval. A minus-strand window is reverse-complemented before scoring, so position 1 of that sequence is the last genomic base.

## Calls

| Status | Elements | Meaning |
| --- | ---: | --- |
| present | 30 | Best score >= 20.86 |
| absent | 189 | Best hit is below 20.86 |
| no_hit | 0 | MAPPED window with no FIMO hit |
| unscored | 171 | UNDETERMINED or ABSENT; not a motif-loss call |

Sum: **390 / 390**. Scored elements: **219**.

Finite scores (present and absent only): minimum **-14.1939**, median **-1.7449**, maximum **32.2857**.

Scan-window length: minimum **91 bp**, maximum **127 bp**. Windows clipped at a chromosome end: **0**.

## Spot check

**20** MAPPED elements, chosen with seed `20261108` and then sorted. Intervals below are zero-based and half-open. The link opens the scan window in the UCSC mm39 browser; that position is one-based. Best hit is the one-based UCSC position of the top-scoring FIMO hit and links to it. Read is the genomic strand to compare against the RE1 consensus. The observation column is left blank for a manual check.

| Element | Motif interval | Scan window | Best hit | Read | Status | Score | Browser observation |
| --- | --- | --- | --- | :---: | --- | ---: | --- |
| REST_chr8:101571806-101572006_Ref | chr15:36496831-36496852 (+) | [chr15:36496791-36496892 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:36496792-36496892) | [chr15:36496844-36496864](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:36496844-36496864) | - | absent | 9.8878 | |
| REST_chr8:102093188-102093388_Ref | chr15:36902273-36902293 (+) | [chr15:36902233-36902333 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:36902234-36902333) | [chr15:36902236-36902256](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:36902236-36902256) | + | absent | -8.4898 | |
| REST_chr8:116257729-116257929_Ref | chr15:50297744-50297764 (+) | [chr15:50297704-50297804 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:50297705-50297804) | [chr15:50297778-50297798](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:50297778-50297798) | - | absent | -9.9898 | |
| REST_chr8:121774607-121774807_Ref | chr15:55728139-55728159 (+) | [chr15:55728099-55728199 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:55728100-55728199) | [chr15:55728106-55728126](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:55728106-55728126) | + | absent | -2.1837 | |
| REST_chr8:133376750-133376950_Ref | chr15:66056956-66056977 (+) | [chr15:66056916-66057017 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:66056917-66057017) | [chr15:66056957-66056977](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:66056957-66056977) | + | absent | 19.8367 | |
| REST_chr8:142046316-142046516_Ref | chr15:73314496-73314509 (+) | [chr15:73314456-73314549 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:73314457-73314549) | [chr15:73314525-73314545](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:73314525-73314545) | - | absent | 2.4490 | |
| REST_chr8:142726208-142726408_Ref | chr15:73860436-73860450 (+) | [chr15:73860396-73860490 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:73860397-73860490) | [chr15:73860416-73860436](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:73860416-73860436) | - | absent | 5.0510 | |
| REST_chr8:144126633-144126833_Ref | chr15:74869409-74869430 (+) | [chr15:74869369-74869470 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:74869370-74869470) | [chr15:74869388-74869408](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:74869388-74869408) | + | absent | -7.5408 | |
| REST_chr8:144473309-144473509_Ref | chr15:75592012-75592059 (+) | [chr15:75591972-75592099 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:75591973-75592099) | [chr15:75592002-75592022](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:75592002-75592022) | + | absent | -6.4490 | |
| REST_chr8:145558316-145558516_Ref | chr15:76404510-76404531 (+) | [chr15:76404470-76404571 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:76404471-76404571) | [chr15:76404478-76404498](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:76404478-76404498) | + | absent | -9.5612 | |
| REST_chr8:17219769-17219969_Ref | chr8:41051354-41051374 (+) | [chr8:41051314-41051414 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr8:41051315-41051414) | [chr8:41051336-41051356](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr8:41051336-41051356) | + | absent | 5.2449 | |
| REST_chr8:21458938-21459138_Ref | chr14:71309842-71309863 (-) | [chr14:71309802-71309903 (-)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr14:71309803-71309903) | [chr14:71309843-71309863](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr14:71309843-71309863) | + | absent | 17.7245 | |
| REST_chr8:22241294-22241494_Ref | chr14:70574202-70574235 (-) | [chr14:70574162-70574275 (-)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr14:70574163-70574275) | [chr14:70574215-70574235](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr14:70574215-70574235) | - | absent | -2.6939 | |
| REST_chr8:31259668-31259868_Ref | chr5:31972647-31972668 (+) | [chr5:31972607-31972708 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr5:31972608-31972708) | [chr5:31972648-31972668](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr5:31972648-31972668) | + | present | 22.2959 | |
| REST_chr8:31629279-31629479_Ref | chr8:33217570-33217591 (-) | [chr8:33217530-33217631 (-)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr8:33217531-33217631) | [chr8:33217550-33217570](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr8:33217550-33217570) | - | absent | -4.4490 | |
| REST_chr8:57358098-57358298_Ref | chr4:4137879-4137890 (+) | [chr4:4137839-4137930 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr4:4137840-4137930) | [chr4:4137875-4137895](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr4:4137875-4137895) | + | absent | -3.6837 | |
| REST_chr8:65289026-65289226_Ref | chr3:17847414-17847433 (+) | [chr3:17847374-17847473 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr3:17847375-17847473) | [chr3:17847448-17847468](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr3:17847448-17847468) | - | absent | -8.0510 | |
| REST_chr8:69794663-69794863_Ref | chr1:12102373-12102393 (+) | [chr1:12102333-12102433 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr1:12102334-12102433) | [chr1:12102373-12102393](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr1:12102373-12102393) | + | absent | 3.8469 | |
| REST_chr8:80959232-80959432_Ref | chr3:9004712-9004726 (+) | [chr3:9004672-9004766 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr3:9004673-9004766) | [chr3:9004727-9004747](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr3:9004727-9004747) | + | absent | -6.4286 | |
| REST_chr8:99452192-99452392_Ref | chr15:34848490-34848511 (+) | [chr15:34848450-34848551 (+)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:34848451-34848551) | [chr15:34848491-34848511](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr15:34848491-34848511) | + | absent | 10.4388 | |

## Boundaries

A MAPPED window means the motif interval could be scored. **present** means the best FIMO score on that window reached 20.86. It does not prove REST binding in mouse. **unscored** is missing alignment, not a negative score. **ABSENT** remains an alignment gap, not a demonstrated deletion. This table does not estimate repression or compare models.

## Reproduction

Run `make pilot-fimo` after `orthologs.mm39.csv` exists. The command is offline. It does not rebuild the lift. Re-running replaces this report and `fimo_scores.csv`, including any browser notes added to the draft.

| Input | MD5 |
| --- | --- |
| ortholog_sidecar | `9b3341227493984ab6aef42efa574800` |
| JASPAR_matrix | `4de4483fff043233a0f077d2731d7275` |
| mm39_2bit | `db2e9ace19fb84697ff1c5a4c709599d` |
