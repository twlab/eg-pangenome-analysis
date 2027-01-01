# Supplementary Table 4 · Accessibility on intervals measured by both platforms

## Purpose

Compare Oxford Nanopore (ONT) and PacBio (PB) Fiber-seq accessibility on identical donor intervals.

## Input

[paired.tsv](input/paired.tsv) gives panel, locus, path, interval length and the two overlap-weighted accessibility percentages. The file contains 89 autosomal pairs and two separate MICB pairs. Only initial and additional panel rows enter this table.

## Output

Three rows report counts by positivity pattern and median absolute differences in percentage points for the initial, additional and pooled sets. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Count each interval once. Zero denotes two measured zeros, ONT and PB denote positive means on one platform only, and Both denotes two positive means. Compute All across every interval and Nonzero after excluding double zeros. Pool individual intervals before taking the pooled median.
