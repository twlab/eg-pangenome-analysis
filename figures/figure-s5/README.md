# Supplementary Figure S5 · Methylation at two AluYb8 copies

## Purpose

Compare methylation at two aligned 153-bp segments on chromosome 6, after GRCh38 bases 31,498,631 (MICB) and 43,313,166. Each pair uses the same haplotype label, assembly and contig. This comparison describes two copies without establishing a cause for their difference.

## Input

- [`hits.tsv`](input/hits.tsv) and [`summary.json`](input/summary.json) summarize the screen of 132 sequences at 88 loci, the aligned CpG offsets and the single mismatch. The input begins after alignment and omits the nucleotide sequences.
- [`identity.tsv`](input/identity.tsv) and [`annotations.tsv`](input/annotations.tsv) identify the native tracks, assembly intervals and repeat annotations. Source URLs record provenance and are never fetched.
- **a–c** [`sites.tsv`](input/sites.tsv) contains 210 pairs of native methylation values and [`paired.tsv`](input/paired.tsv) gives the corresponding 14 within-sample means for each copy. Native intervals are zero-based and half-open. Cytosine positions are one-based. The second copy is oriented to MICB.
- **d** [`contexts.tsv`](input/contexts.tsv) reports the nested context filters and paired differences in percentage points.

## Output

The script writes `Figure-S5.pdf`, `Figure-S5.svg`, `Figure-S5.png` (300 dpi) and `Figure-S5.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. It also runs [verify.py](verify.py), which you can run separately with `python verify.py`. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The scripts match the 15 shared CpGs, exclude the additional CpG at aligned position 75 and recompute the two means for each sample. They use the mismatch position and segment bounds to retain 15, 13, 10 and 5 CpGs for 0, 5, 10 and 20 bp of identical flanking context on each side. The second copy has the higher mean in all 14 pairs at each threshold.

![Paired AluYb8 methylation heatmaps, sample means and differences by flanking context.](preview.png)
