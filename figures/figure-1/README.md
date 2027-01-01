# Figure 1. Methylation across alternative alignments and insertion boundaries

## Purpose

Which cytosines contribute to an insertion mean? At *MICB*, the pairwise and graph alignments in panel b place a 178-bp interval 38 bases apart. Four of 29 shared reference CpGs map to different native cytosines. Panel c asks a separate question. Moving from the Minigraph–Cactus boundary to the Minigraph boundary eight bases upstream replaces two CpGs measuring 15.62% and 17.24% with two measuring 0%. Both intervals contain 15 CpGs. Mean methylation falls from 6.97% to 4.78% with all measurements held fixed.

Panel d tests how often an equivalent placement **could** change the mean by at least one percentage point in 88 selected autosomal loci. Using the graph placement as the baseline and retaining its CpG count, 866 of 3,833 complete donor–locus observations qualify. Within eight bases, 320 qualify. The screen favored insertions with shared CpGs, excluded *MICB* and allowed donors to recur across loci. These proportions describe placement sensitivity in this panel. They cannot tell us how often two graph builds choose different boundaries.

## Input

| File | Use |
| --- | --- |
| [micb.png](input/micb.png) and [micb-s-8-detail.png](input/micb-s-8-detail.png) | WashU Tube and Boundaries captures for GRCh38 chr6:31,498,401–31,498,900. Panel a crops the toolbar and footer. Panel c adds callouts to the saved view. |
| [placement.tsv](input/placement.tsv) and [gaps.tsv](input/gaps.tsv) | HG00438 haplotype 1 (CM089172.1) methylation measurements, reference assignments and the pairwise gap. |
| [boundaries.tsv](input/boundaries.tsv) | The 18 sequence-equivalent placements, from −8 to +9 bp relative to Minigraph–Cactus at 0. The alignment gap in panel b falls outside this range. |
| [paths.tsv](../../tables/_shared/input/paths.tsv) and [cpg.tsv](../../tables/table-12/input/cpg.tsv) | Native intervals, shift bounds and ONT methylation percentages for the sensitivity screen. |

The *MICB* inputs use one-based inclusive coordinates. Both C and G must lie inside the placement. [Table 11](../../tables/table-11/) compares the two observed graph intervals. The [Table 12](../../tables/table-12/) analysis uses zero-based half-open intervals, retains measured zeros and requires observations at every possible site across the full range of shifts.

## Output

The script writes `Figure1.png` (300 dpi), `Figure1.pdf`, `Figure1.svg` and `Figure1.tiff` (600 dpi) under `output/` alongside four tables.

| Table | Contents |
| --- | --- |
| `changed.tsv` | Four reassigned reference cytosines and both native positions and scores. |
| `boundaries.tsv` | Native cytosines, counts and mean methylation for each of 18 placements. The 13 CpGs present throughout average 5.51%. |
| `exchanged.tsv` | The two entering and two departing CpGs when moving from 0 to −8 bp. |
| `sensitivity.tsv` | Counts, percentages, common denominator and number of qualifying loci for all six points in panel d. |

Each observation counts at most once per comparison and range. The rows overlap. The first permits any pair of placements. The second requires equal CpG counts. The third also requires one placement at the graph boundary. The ±8 bp limit applies to each placement relative to the graph, so two alternatives in the first two rows can be 16 bases apart.

## Script

Run [run.py](run.py) from this directory using the [repository dependencies](../../requirements.txt).

```sh
python run.py
```

The script recomputes panel d directly from the Table 12 inputs and checks each total against all 88 loci. It works offline without running other scripts first. It uses archived alignments and placement bounds and does not launch the browser or realign the DNA. [Supplementary Figure S10](../figure-s10/) covers eligibility across 44 autosomal windows.

![Two MICB browser views, four CpG reassignments and the frequency of changes across equivalent insertion boundaries](preview.png)
