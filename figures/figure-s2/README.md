# Supplementary Figure S2 · Accessibility on native paths

## Purpose

Compare Fiber-seq accessibility, Oxford Nanopore (ONT) methylation and Kinnex coverage on the same insertion paths. The final panel compares ONT and PacBio accessibility on fully covered intervals.

## Input

The tables summarize HPRC Epigenome tracks on native assemblies.

- **a** [`Source-S2a.tsv`](input/Source-S2a.tsv) contains 20 accessibility intervals and 15 methylation values for the 178-bp MICB insertion on HG00438 haplotype 1. Insertion positions start at one.
- **b** [`Source-S2b.tsv`](input/Source-S2b.tsv) and [`Source-S2b-Fiber.tsv`](input/Source-S2b-Fiber.tsv) provide shared CpG values, strand coverage and 361 accessibility intervals. Sixteen of the 97 insertion paths had a listed accessibility track. A dash marks an unlisted track and gray marks an absent record. Measured zeros are retained.
- **c** [`Source-S2c.tsv`](input/Source-S2c.tsv) contains 89 interval pairs from 48 loci in five donors, excluding the separate MICB example. Native coordinates `start0` and `end0` are zero-based and half-open.

## Output

The script writes `Figure-S2.pdf`, `Figure-S2.svg`, `Figure-S2.png` (300 dpi) and `Figure-S2.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The script checks the first panel’s interval boundaries and recalculates length-weighted accessibility in panel b. For panel c it subtracts each supplied PacBio mean from its ONT counterpart and checks the counts of pairs with zero, one or two positive means. The same donors recur across loci.

![Accessibility and methylation at MICB, coverage by path and signed ONT minus PacBio differences.](preview.png)
