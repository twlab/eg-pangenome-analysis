# Supplementary Table 9 · Browser checks for the two donor matrices in Fig. 2

## Purpose

Verify that changing the browser lane order reverses the signed difference while preserving the selected CpG, both percentages and missing counterparts.

## Input

[sites.tsv](input/sites.tsv) gives expected graph and zero-based native coordinates, percentages and unrounded differences for 2,863 measured pairs and three losses. [pins.tsv](input/pins.tsv) holds 11,464 recorded browser selections, one per site, lane and order. The two percentage columns always follow Alu and direct path identity. The displayed difference follows lane order.

## Output

Two rows count donors, measured pairs, CG opposite CA, paired CGs over GRCh38 CA and individual measured zeros. The 16 additional chromosome 5 donors shown in Supplementary Fig. S9 are outside Fig. 2. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Join observations by locus, donor and native cytosines. Check both source lanes (0 and 1) in both orders against the expected two-decimal readout. A missing reference CpG identifies a gain at these loci. A missing direct CpG leaves the difference undefined. Count each site once after all four checks. The script reads archived browser observations offline.
