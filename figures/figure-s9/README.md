# Supplementary Figure S9. Chromosome 5 methylation with and without the −5 CpG

## Purpose

Test how much the junction-sensitive CpG at −5 contributes to the regional methylation difference in 16 additional donors across five AluYa5 insertion paths. Panel a shows the eight flanking sites at GRCh38 chr5:3,995,080. Panel b compares each donor’s regional mean before and after omitting −5. These donors are separate from the 80 shown in Figure 2e.

## Input

| File in [input/](input/) | Use |
| --- | --- |
| [sites.tsv](input/sites.tsv) | 126 paired measurements from the additional donors. Each row gives the donor, insertion path, signed offset, shared graph CpG, zero-based cytosine coordinates and two methylation percentages. |
| [unpaired.tsv](input/unpaired.tsv) | HG02280 and NA18906 have CG opposite CA at −21. Both cells are gray and contribute no difference. |

Negative offsets are on the left flank and positive offsets are on the right. Measured zeros enter the mean, including the two zero percentages for NA20762 at +52.

## Output

The script writes `Figure-S9.png` (300 dpi), `Figure-S9.pdf`, `Figure-S9.svg` and `Figure-S9.tiff` (600 dpi) under `output/` alongside three tables.

| Table | Contents |
| --- | --- |
| `differences.tsv` | Alu-bearing minus direct methylation, in percentage points (pp), for each measured pair. |
| `donors.tsv` | Paired counts and means with and without −5, ranked by the full mean as in both panels. |
| `regional.tsv` | Equally weighted donor means, positive counts and descriptive 95% donor bootstrap intervals for each comparison. |

## Script

Run [run.py](run.py) from this directory with Python, NumPy, Matplotlib and Pillow installed.

```sh
python run.py
```

The script checks the 126 measured and two unpaired cells, then repeats the comparison without −5. All 16 donors have positive means across shared sites (+24.25 pp overall). After omitting −5, 15 remain positive (+20.70 pp overall). The script uses 10,000 resamples with seed 20270101 for each interval. It runs offline and uses a font fallback if Arial is unavailable.

![Supplementary Figure S9 showing eight CpGs and matched regional means for 16 donors](preview.png)
