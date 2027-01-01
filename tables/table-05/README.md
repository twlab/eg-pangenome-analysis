# Supplementary Table 5 · Kinnex records by insertion length at MICB

## Purpose

Count paths with strand-specific RNA overlap at each insertion length and locate minus-strand record starts relative to the shared graph node.

## Input

[overlaps.tsv](input/overlaps.tsv) contains 97 insertion paths. Haplotype-specific and combined track overlaps are in bases. A blank overlap denotes an unlisted track, while 0 denotes a listed track without an overlap. The signed start offset uses the first base of the shared 153-bp node as zero.

## Output

Eight length rows and one total row distinguish all 97 paths from the 85 with both strands listed. The script writes `output/table.tsv` and checks every cell against [reference.tsv](reference.tsv).

## Script

Run [run.py](run.py) from this directory using Python 3.11. The script uses only the standard library.

```sh
python run.py
```

Count each path once per endpoint. Near requires a minus-strand overlap whose lowest record start falls from −4 through 0 bp. Combined counts minus-strand overlaps in the combined tracks. These records describe processed signals and cannot identify transcript ends.
