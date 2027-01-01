# Supplementary Figure S1 · Sensitivity to sample selection

## Purpose

Compare methylation profiles between insertion lengths A and B. The score measures the percentage reduction in squared error when the mean centered profile from A is used to estimate B, relative to each B sample’s own mean. A negative score means that error increased.

## Input

The three tables contain summary statistics from the HPRC release 2 comparison.

- **a** [`Source-S1a.tsv`](input/Source-S1a.tsv) gives all seven negative initial scores among 44 loci. Refitting replaces the A samples and retains the original B samples.
- **b** [`Source-S1b.tsv`](input/Source-S1b.tsv) gives group means, centered means and score contributions for five CpGs at the chromosome 7 example and ten at the chromosome 16 example.
- **c** [`Source-S1c.tsv`](input/Source-S1c.tsv) pairs the initial comparison with a second comparison using new samples in both groups. The two sets are disjoint within each of the 16 eligible loci.

## Output

The script writes `Figure-S1.pdf`, `Figure-S1.svg`, `Figure-S1.png` (300 dpi) and `Figure-S1.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The script centers the group means, recalculates both Pearson correlations and checks the summed site contributions against the two initial scores. It plots the supplied refit scores and verifies that eight of the 16 scores rose and eight fell. It starts from locus and site summaries, so the donor selection is fixed.

![Seven negative scores, two examples of centered methylation and 16 comparisons using new samples.](preview.png)
