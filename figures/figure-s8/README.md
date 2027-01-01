# Supplementary Figure S8 · Paired methylation differences at eight Alu loci

## Purpose

Compare methylation near eight Alu junctions with outer flanks and with direct/direct controls. Examine the chromosome 5 junction in detail and evaluate the selected CpG in held-out donors at each of five additional loci.

## Input

- [`pairs.tsv`](input/pairs.tsv) records the donor groups, split assignments and inclusion flags. [`sites.tsv`](input/sites.tsv) contains 15,220 paired-site records with graph identifiers, flank categories and methylation values. Empty values are missing. Measured zeros are retained.
- **a, b** [`regions.tsv`](input/regions.tsv) and [`controls.tsv`](input/controls.tsv) give the regional estimates and differences in mean absolute methylation differences between Alu/direct and direct/direct donors.
- **c, d** [`site_means.tsv`](input/site_means.tsv) and [`split_sites.tsv`](input/split_sites.tsv) give the site estimates and discovery and held-out comparisons. The open diamond at −5 bp marks a site sensitive to the chromosome 5 junction placement.

## Output

The script writes `Figure-S8.pdf`, `Figure-S8.svg`, `Figure-S8.png` (300 dpi) and `Figure-S8.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. It also runs [verify.py](verify.py), which you can run separately with `python verify.py`. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The scripts recompute signed differences (Alu-bearing minus direct), regional donor means and common-site controls. Panel a requires five paired sites per donor and ten donors, leaving seven qualifying loci. Panel d selects the largest signed mean among sites with at least five donors and 80% discovery coverage, then checks the same graph site in held-out donors. The scripts verify the plotted 95% percentile intervals using 10,000 donor resamples, independently within each group for panel b.

![Alu flank comparisons, matched controls, chromosome 5 sites and discovery versus held-out estimates.](preview.png)
