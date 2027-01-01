# Supplementary Figure S10. CpG correspondence across autosomes

## Purpose

Which regions allow a comparison between graph and pairwise CpG assignments? We tested six haplotypes per window. In windows from bins with median branch counts, 130 of 132 comparisons qualified. At maximum branch counts, 58 of 132 qualified. The native CpG comparison includes only those 188 eligible observations.

## Input

- [attempts.tsv](input/attempts.tsv) gives the status of each of 264 comparisons. We examined both haplotypes of HG00438, HG01496 and NA18522 in 44 windows.
- [native-cpg.tsv](input/native-cpg.tsv) gives native cytosines and their GRCh38 assignments. Coordinate columns ending in `c0` start at zero. `NA` means no conserved pair.

For each GRCh38 autosome, the study ranked fully called 100-kb bins by outgoing branch count and then coordinate. It chose the central 1,024 bases of the median bin (upper middle for an even count) and the maximum bin. A high branch count in the surrounding bin need not imply a complex central window. Eligibility required a single unambiguous forward projection with both endpoints in order.

Each eligible sequence was aligned twice to the reference with identical affine scores. Reversing both strings for the second alignment and restoring their order afterward allowed ties to resolve differently. The archived calls compare these two assignments with the graph at every native CpG.

## Output

The script writes `Figure-S10.png` (300 dpi), `Figure-S10.pdf`, `Figure-S10.svg` and `Figure-S10.tiff` (600 dpi) under `output/` alongside three tables.

| Table | Contents |
| --- | --- |
| `eligibility.tsv` | Eligible comparisons out of six in each window. |
| `concordance.tsv` | Of 2,186 native CpGs, all three assignments agree on a reference cytosine at 2,127, find no conserved pair at 47 and disagree at 12. |
| `disagreements.tsv` | The 12 native sites in the maximum-count chromosome 17 window. The graph agrees with the forward alignment at eight and the reversed alignment at four. |

For example, at native position 185,924 on CM086380.1, the graph and reversed alignment give chr17:250,228 and the forward alignment gives chr17:250,302 (one-based). These equally scoring alignments differ by 74 bases at this site. Agreement with either alignment cannot establish ancestry.

## Script

Run [run.py](run.py) from this directory using the [repository dependencies](../../requirements.txt).

```sh
python run.py
```

The script checks all window counts, exclusion reasons and coding of the three reference assignments. It starts from the archived calls and runs offline without repeating the alignments. [Figure 1](../figure-1/) presents a separate sensitivity analysis of insertion boundaries.

![Eligibility grid. Darker cells indicate more qualifying haplotypes, with six attempted in each window.](preview.png)
