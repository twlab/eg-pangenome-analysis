# Browser replay at the chromosome 5 AluYa5 insertion

## Purpose

Check whether the saved EG3 readouts agree with the numerical analysis at eight sites flanking GRCh38 chr5:3,995,080. Reversing the lanes should reverse the sign. A measured zero counts toward the donor mean. A missing partner cannot contribute a difference.

## Inputs

- [Browser readouts](input/replay.tsv) contain the two lane orders from the recorded session, keyed by donor and graph CpG. Columns ending in C1 are one-based positions.
- [Figure 2](../../figures/figure-2/input/pairs.tsv) supplies the 80 original donors. [Figure S9](../../figures/figure-s9/input/) supplies 16 additional donors, including two CG/CA comparisons. Columns ending in C0 are zero-based.
- The [source notes](../../SOURCES.md) identify the build. This check starts at saved site-level readouts. It does not rerun Chrome or fetch reads.

## Script

Run `python run.py` in this folder. The [script](run.py) uses the Python standard library. It verifies coordinates, percentages, differences, displayed rounding and CpG losses, then recomputes each donor's mean with and without the site at −5.

## Output

`output/donors.tsv` has 96 rows. The two groups contain 640 and 126 pairs respectively. Both lane orders describe the same observations. At +52 in NA20762 both lanes report zero. At −21 in HG02280 and NA18906 the direct path has CA and the difference is blank. These checks measure implementation agreement, not independent biological replication.
