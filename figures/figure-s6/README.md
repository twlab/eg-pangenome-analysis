# Supplementary Figure S6 · CpG correspondence across two SVA lengths

## Purpose

Compare CpG positions and methylation on 1,580-bp and 1,620-bp insertions after GRCh38 chr20 base 5,287,770. The figure uses the SVA family designation because repeat annotation and local consensus alignment disagree on the subtype.

## Input

- **a** [`groups.tsv`](input/groups.tsv) gives path lengths, graph keys and zero-based cytosine offsets without nucleotide sequences. [`placements.json`](input/placements.json) lists the sequence-equivalent 40-bp gap starts from the alignment.
- **b, c** [`matched-cells.tsv`](input/matched-cells.tsv) and [`additional-cells.tsv`](input/additional-cells.tsv) contain the initial and additional native measurements at 82 shared CpGs. Native cytosines are one-based. [`annotated.tsv`](input/annotated.tsv) gives zero-based, half-open assembly and repeat intervals.
- [`sites.tsv`](input/sites.tsv) gives the expected site means and offsets. [`sensitivity.tsv`](input/sensitivity.tsv) records the centered-profile error estimates for five site subsets in each sample set.

## Output

The script writes `Figure-S6.pdf`, `Figure-S6.svg`, `Figure-S6.png` (300 dpi) and `Figure-S6.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. It also runs [verify.py](verify.py), which you can run separately with `python verify.py`. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The scripts check 8,118 measurements from 99 donors and recompute the unweighted means. Of 82 shared CpGs, 37 retain their offset and 45 shift by 40 bp. The scripts test the 27 candidate gap placements against the graph pairs, identify 18 consistent placements and recalculate the error reductions. For the 80 sites within the repeat the reductions are 46.8% and 53.5% in the two sets.

## Related check

[The EG3 link audit](../../analyses/sva-links/) checks all 82 shared sites and three sites found only on the longer path. It reconstructs the saved readouts from the public measurements and includes an optional rerun of the EG3 matching code.

![Offset differences and two sets of group mean methylation profiles across 82 shared CpGs.](preview.png)
