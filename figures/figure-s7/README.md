# Supplementary Figure S7 · Paired methylation at the PTPRN2 insertion

## Purpose

Compare methylation on Alu-bearing and direct haplotypes at the PTPRN2 junction after GRCh38 chr7 base 157,558,083. The +76 CpG was selected in the initial survey. Both donor sets come from the same HPRC resource.

## Input

- **a** [`chr7.tsv`](input/chr7.tsv) contains 66 native ONT methylation values from the browser export for HG00438. Coordinates are one-based. Orange links the shared cytosine at GRCh38 chr7 base 157,558,159.
- **b, c** [`cpg.tsv`](input/cpg.tsv) contains 4,972 PTPRN2 site pairs from the proximal and outer flanks, with values for the Alu-bearing (`I`) and direct (`D`) paths. [`sites.tsv`](input/sites.tsv) gives 42 site estimates at this junction. The script uses graph CpG `179112244+:28/179112245+:1` for +76.
- **d** [`focal.tsv`](input/focal.tsv) and [`regions.tsv`](input/regions.tsv) summarize +76, the proximal flanks with and without +76, and the outer flanks.

## Output

The script writes `Figure-S7.pdf`, `Figure-S7.svg`, `Figure-S7.png` (300 dpi) and `Figure-S7.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. It also runs [verify.py](verify.py), which you can run separately with `python verify.py`. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The scripts recompute 42 site estimates, two focal estimates and six regional estimates, including 95% percentile intervals from 10,000 donor resamples per estimate. Signed differences are I minus D in percentage points. At +76, 101 of 106 donors have higher methylation with the Alu. At +281 only 72 of the 75 additional donors have a pair, so the other three are omitted at that site.

![PTPRN2 haplotypes, paired site differences, donor values at +76 and regional contrasts.](preview.png)
