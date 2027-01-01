# Supplementary Figure S4 · Opening graph windows at three loci

## Purpose

Measure how window width and locus affect the time, transferred data and memory needed to display GRCh38 and both HG00438 haplotypes in the browser.

## Input

[`steps.tsv`](input/steps.tsv) contains 159 recorded browser actions. The figure uses the 45 rows with `mode=replay` and `action=open`, comprising three fresh Chrome runs at each of three loci and five widths. Live requests, pans and zooms are excluded.

| Panel | Measurement | Field or calculation |
| --- | --- | --- |
| a | Preset selection to three visible lanes | `ms` |
| b | Final worker reply to the second complete frame | `postQueryMs` |
| c | Graph and path index response bodies in MiB | `(graphBytes + indexBytes) / 1048576` |
| d | Peak sampled resident memory in MiB | `peakMiB` |

## Output

The script writes `Figure-S4.pdf`, `Figure-S4.svg`, `Figure-S4.png` (300 dpi) and `Figure-S4.tiff` (600 dpi, LZW) to `output/`. The [reference preview](preview.png) is the image embedded in the supplement.

## Script

Run from this directory with Python 3.11, NumPy, Matplotlib and Pillow.

```sh
python run.py
```

[run.py](run.py) reads local files and checks panel alignment before export. The original rendering used Arial. Matplotlib falls back to DejaVu Sans when Arial is unavailable.

The script reanalyzes the recorded actions offline. It verifies trial identities and computes medians and ranges across the 39 successful opens. Crosses mark the two conditions with no successful opens at the maximum-branch-count locus on chromosome 1. All three trials failed at both 50 and 150 kb. Time to failure is excluded. Sampled memory can count shared pages twice and miss brief peaks.

![Timing, transferred bytes and peak resident memory across three loci and five window widths.](preview.png)
