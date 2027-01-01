# Figure 1. Methylation across alternative alignments and insertion boundaries

## Purpose

At *MICB*, four of 29 reference CpGs map to different native cytosines under pairwise and graph alignments. A separate comparison holds the native scores fixed and shifts the insertion boundary by eight bases. Both intervals contain 15 CpGs, but exchanging two sites changes mean methylation from 6.97% to 4.78%. Panel d puts the alignment comparison in context across 44 autosomal windows.

## Input

| File in [input/](input/) | Use |
| --- | --- |
| [micb.png](input/micb.png) and [micb-s-8-detail.png](input/micb-s-8-detail.png) | Saved WashU Tube and Boundaries views in panels a and c. The reference window is GRCh38 chr6:31,498,401–31,498,900. |
| [placement.tsv](input/placement.tsv) and [gaps.tsv](input/gaps.tsv) | Native methylation percentages and alignment assignments for HG00438 haplotype 1 (CM089172.1), with pairwise gap coordinates. |
| [boundaries.tsv](input/boundaries.tsv) | The 18 previously identified equivalent placements of the 178-bp insertion. Shift 0 denotes Minigraph–Cactus and −8 denotes Minigraph. |
| [attempts.tsv](input/attempts.tsv) and [native-cpg.tsv](input/native-cpg.tsv) | Eligibility for six haplotypes per window and three reference assignments per native CpG. `NA` indicates no conserved pair. |

The *MICB* positions are one-based. Both C and G must fall inside an inclusive interval. The autosomal columns ending in `c0` use zero-based coordinates. The script starts from the archived placements and browser captures. It does not realign sequences, enumerate equivalent boundaries from DNA or launch the browser.

## Output

The script writes `Figure1.png` (300 dpi), `Figure1.pdf`, `Figure1.svg` and `Figure1.tiff` (600 dpi) under `output/` alongside four tables.

| Table | Contents |
| --- | --- |
| `changed.tsv` | The four reassigned reference cytosines, both native positions and their measured methylation percentages. |
| `boundaries.tsv` | CpG positions, counts and mean methylation for all 18 placements. |
| `eligibility.tsv` | Eligible haplotypes per window, grouped by chromosome and branch-count stratum. |
| `concordance.tsv` | Of 2,186 native CpGs, 2,127 agree on a reference CpG, 47 have no conserved pair and 12 disagree. |

## Script

Run [run.py](run.py) from this directory with Python, NumPy, Matplotlib and Pillow installed.

```sh
python run.py
```

The script checks the panel counts, including 130 of 132 eligible comparisons at median branch counts and 58 of 132 at maximum branch counts. It runs offline and uses a font fallback if Arial is unavailable.

![Figure 1 showing MICB browser captures, alternative alignments and eligibility across autosomes](preview.png)
