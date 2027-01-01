# Figure 2. Methylation at shared CpGs flanking polymorphic Alu insertions

## Purpose

Compare the Alu-bearing and direct haplotypes within each donor. The figure shows individual CpGs and donor profiles at the *PTPRN2* AluYb8 and chromosome 5 AluYa5, the *PTPRN2* +76 site in two donor groups, and regional means across eight loci. All differences are Alu-bearing minus direct, in percentage points (pp).

## Input

| File in [input/](input/) | Use |
| --- | --- |
| [ptprn2.png](input/ptprn2.png) | Saved WashU Epigenome view of HG00438 at *PTPRN2* +76 for panel a. |
| [pairs.tsv](input/pairs.tsv) | 4,324 measured donor–CpG pairs across eight loci. The two heatmaps use 2,863 of these pairs. |
| [unpaired.tsv](input/unpaired.tsv) | Three *PTPRN2* +281 comparisons with CG on the Alu-bearing haplotype and CA on the direct haplotype. These appear in gray and contribute no difference. |

In the paired table, `first` and `second` are the Alu-bearing and direct methylation percentages. Columns ending in `C0` give zero-based cytosine coordinates. Both distances from the junction must be below 300 bp. The `split` column identifies the initial and additional donors at *PTPRN2*. Preserve row order to reproduce the original bootstrap draws.

## Output

The script writes `Figure2.png` (300 dpi), `Figure2.pdf`, `Figure2.svg` and `Figure2.tiff` (600 dpi) under `output/` alongside four tables.

| Table | Contents |
| --- | --- |
| `differences.tsv` | Paired values and differences for the 106 *PTPRN2* donors and 80 chromosome 5 donors. Forty donors occur at both loci. |
| `site_means.tsv` | Mean differences and intervals at 21 *PTPRN2* and eight chromosome 5 sites. |
| `focal.tsv` | *PTPRN2* +76 means of +29.2 pp in 31 initial donors and +31.3 pp in 75 additional donors. |
| `regions.tsv` | Regional summaries after requiring five or more pairs per donor. Panel g displays an estimate only for loci with at least ten eligible donors. |

## Script

Run [run.py](run.py) from this directory with Python, NumPy, Matplotlib and Pillow installed.

```sh
python run.py
```

The script calculates within-donor differences, averages across sites for regional comparisons, and resamples donors 10,000 times per plotted estimate to obtain descriptive 95% percentile intervals. It checks the three unpaired cells and the 40-donor overlap. The saved browser panel is read locally. A font fallback is used if Arial is unavailable.

![Figure 2 showing a browser view, site estimates, donor heatmaps and regional comparisons](preview.png)
