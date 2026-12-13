# Pilot mouse ortholog sequences and motif-window coverage

## Coordinate and mapping contract

Input: **390 canonical chr8 elements**, expected 390; element width 200 bp. Both tracks use **minMatch=0.5**, with no -multiple flag. No thresholds were lowered.

Configured MOTIF_SPAN=(90, 110) is **zero-based, both endpoints inclusive**. For plus-strand elements [s,e), motif BED is [s+90,s+111); for minus-strand elements it is [e-111,e-90). All input motif windows are asserted to be 21 bp. The authors' one-based FIMO positions 91–111 become zero-based inclusive 90–110. Published oligo/score regression fixtures are checked separately by make pilot-validate.

## Three-way calls

| Call | Observed | Meaning |
| --- | ---: | --- |
| MAPPED | 219 | Both tracks lifted; motif lies within its element on the same chromosome/strand |
| UNDETERMINED | 14 | Exactly one track lifted; exclude mouse downstream, never call a loss |
| ABSENT | 157 | Neither track lifted; candidate alignment loss, not proven biological loss |

Sum: **390 / 390**, expected **390 / 390**: **PASS**. Every input ID occurs once in the sidecar.

| Track combination | Elements |
| --- | ---: |
| both_lifted | 219 |
| element_only_motif_unmapped | 8 |
| motif_only_element_unmapped | 6 |
| neither_lifted | 157 |

The user explicitly approved assigning motif-only lifts to UNDETERMINED. They retain a separate reason and their successfully mapped motif coordinates. No UNDETERMINED element is in the FASTA or silently recoded as ABSENT.

Element-track successes: 227; motif-track successes: 225. Joint-track chromosome/strand/containment checks: 219/219 PASS.

A window passing minMatch 0.5 need not align every one of its 21 source bases. This report distinguishes mapping availability; it does not score motifs or establish motif loss.

## Width-band breakdown within MAPPED

| Original lifted element width | Count |
| --- | ---: |
| Within 160–240 bp inclusive | 159 |
| Outside 160–240 bp (>20% deviation from 200) | 60 |

Width flags refer to the unpadded element, not the extracted sequence. All MAPPED intervals are retained, including those outside the band.

## Sequence extraction and length sanity checks

FASTA records: **219**; expected MAPPED count **219**: **PASS**. Sidecar rows: **390**, expected **390**: **PASS**.

Padding requested: 15 bp on each side of the lifted ELEMENT interval. Chromosome-boundary clipping: **0** elements; actual left/right padding is recorded. Extraction uses BED6 strand and `twoBitToFa -bed=... -noMask mm39.2bit`. Each observed length must equal padded_end - padded_start.

Sequences under 50 bp: **0** (flagged as too short for motif plus context; never dropped). Sequences containing N: **0**.

| Extracted length (bp) | Observed count |
| ---: | ---: |
| 136 | 1 |
| 137 | 1 |
| 139 | 1 |
| 140 | 1 |
| 141 | 1 |
| 142 | 1 |
| 144 | 2 |
| 147 | 2 |
| 148 | 1 |
| 149 | 1 |
| 151 | 1 |
| 152 | 1 |
| 156 | 1 |
| 157 | 1 |
| 168 | 1 |
| 172 | 4 |
| 173 | 2 |
| 174 | 3 |
| 175 | 1 |
| 176 | 1 |
| 179 | 2 |
| 180 | 1 |
| 181 | 1 |
| 184 | 1 |
| 185 | 1 |
| 186 | 3 |
| 187 | 3 |
| 188 | 3 |
| 189 | 1 |
| 190 | 1 |
| 191 | 6 |
| 192 | 1 |
| 193 | 2 |
| 194 | 1 |
| 195 | 2 |
| 196 | 1 |
| 197 | 1 |
| 198 | 2 |
| 199 | 1 |
| 200 | 1 |
| 201 | 4 |
| 202 | 2 |
| 203 | 3 |
| 204 | 5 |
| 205 | 3 |
| 206 | 3 |
| 207 | 1 |
| 209 | 1 |
| 210 | 1 |
| 212 | 2 |
| 213 | 4 |
| 214 | 4 |
| 215 | 4 |
| 216 | 3 |
| 217 | 1 |
| 218 | 2 |
| 219 | 6 |
| 220 | 1 |
| 221 | 6 |
| 222 | 5 |
| 223 | 4 |
| 224 | 3 |
| 225 | 5 |
| 226 | 1 |
| 227 | 6 |
| 228 | 4 |
| 229 | 3 |
| 230 | 9 |
| 231 | 3 |
| 232 | 2 |
| 234 | 2 |
| 235 | 5 |
| 236 | 2 |
| 237 | 2 |
| 238 | 1 |
| 239 | 2 |
| 240 | 1 |
| 242 | 4 |
| 244 | 2 |
| 247 | 2 |
| 248 | 1 |
| 249 | 4 |
| 250 | 2 |
| 255 | 2 |
| 256 | 1 |
| 258 | 2 |
| 259 | 1 |
| 262 | 1 |
| 264 | 1 |
| 270 | 1 |
| 273 | 2 |
| 291 | 1 |
| 314 | 1 |
| 316 | 1 |
| 319 | 1 |
| 336 | 1 |
| 342 | 1 |
| 391 | 1 |
| 504 | 1 |
| 520 | 1 |
| 655 | 1 |
| 1354 | 1 |
| 1462 | 1 |
| 1955 | 1 |
| 3285 | 1 |

## Required genomes and provenance

| Assembly | Status | Observed / expected sequences | Observed / expected bases |
| --- | --- | ---: | ---: |
| hg38 | PASS | 455 / 455 | 3209286105 / 3209286105 |
| mm39 | PASS | 61 / 61 | 2728222451 / 2728222451 |

Both required references also passed their unchanged publisher-MD5 and stable-file checks. No other species genome is inspected.

| Input | Local MD5 |
| --- | --- |
| element mapped BED | `e5d4235223c1ce55f2e20389e436c751` |
| element unmapped BED | `aa9ab5fba66d69b51944c595defff35c` |
| hg38 element CSV | `ea9e93a9c9a831cac9c134ee9cfb3474` |
| hg38->mm39 chain | `5256809040d3ac932a53d16c7b3979b6` |
| motif input BED | `89d384eab245fcd10bec796f014f8913` |
| motif mapped BED | `8b374f8a3a12dc54cf7db2e6c385c0bc` |
| motif unmapped BED | `bf2d54bd59927b4ae5005d8a2fe3dc47` |
| pilot BED | `adddd7523ac5c50bd491d71230d5a628` |

## Files and reproduction

- `data/processed/pilot_mouse/orthologs.mm39.fa`: exactly MAPPED IDs; no fabricated sequences.
- `data/processed/pilot_mouse/orthologs.mm39.csv`: one row per pilot ID, calls/reasons, both tracks, width flags, padded coordinates, and sequence measurements.
- `data/processed/pilot_mouse/motif_window/`: original 21 bp BED, both liftOver outputs, and command log.
- `data/processed/pilot_mouse/ortholog_extraction/`: replayed element track, padded BED, input identities, and extraction log.

Run `make pilot-orthologs` offline. It rebuilds the pilot and element lift, verifies only hg38/mm39, lifts the motif track at the same threshold, and publishes the FASTA/sidecar only after exhaustive accounting and extraction checks. A separate replay of the element track is asserted identical to the existing final outputs, preventing a stale input join. No timestamps or randomized ordering enter these outputs.
