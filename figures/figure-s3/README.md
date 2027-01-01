# Supplementary Figure S3 · Kinnex records at MICB

## Purpose

Determine how the apparent position of the lowest overlapping minus-strand Kinnex record start changes when measured from the insertion boundary or from the shared 153-bp node. These positions describe record boundaries. They do not establish transcript ends.

## Input

[`rna.tsv`](input/rna.tsv) contains 97 HPRC Epigenome insertion paths at MICB, including the native interval, Kinnex track identifiers, overlap lengths and genomic record starts. Offsets are zero-based. A record can start before the insertion.

## Output

The script writes `Figure-S3.pdf`, `Figure-S3.svg`, `Figure-S3.png` (300 dpi) and `Figure-S3.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The script identifies the 85 paths with both strands listed and the 57 with a minus-strand overlap. It checks the coordinate transformation for each record and plots the 53 starts inside the insertion in both coordinate systems. All 57 starts contribute to the comparison with the 65 combined-track records, including four starts before the insertion.

![Kinnex strand coverage and record starts relative to the insertion and shared node.](preview.png)
