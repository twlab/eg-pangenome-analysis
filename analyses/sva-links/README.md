# CpG matching across two chromosome 20 SVA insertion lengths

## Purpose

Does EG3 link a CpG to the same two graph bases after a 40-base insertion? [Supplementary Fig. S6](../../figures/figure-s6/) compares a 1,580-bp path (A) with a 1,620-bp path (B) after GRCh38 chr20 base 5,287,770. At offset 885 on A, the partner is at **925 on B**. Offset 885 on B also contains a CpG, but it belongs to the extra node and has no partner on A. Offsets start at zero.

EG3 linked all 82 shared sites and left the three B-only sites unpaired. Of the 45 shifted sites, matching equal offsets alone would miss 39 and choose the wrong partner for six. A gapped alignment can recover these pairs. The [S6 analysis](../../figures/figure-s6/verify.py) checks 27 sequence-equivalent gap starts, of which 18 preserve all 82 graph pairs.

## Inputs

- [Observed links](input/observed.tsv) record each source offset, graph key, displayed lane order, partner and number of selections. AB places A first. The source column identifies the selected path. A blank partner means that the browser withheld a link. A graph key joins the oriented node ID and one-based within-node address of C and G in that order.
- [Run record](input/run.json) contains totals and a SHA-256 digest of all ordered readouts from the original offline test. It ran [EG3](https://github.com/twlab/eg3/tree/48157de0fb082c424ac5072df1a84a0a91e732b7/eg-browser/src/components/pangenome) on the HPRC release 2 Minigraph–Cactus v2.1 graph at GRCh38 chr20:5,287,271–5,288,270. That test projected the donor paths and linked each internal CpG against the full other lane, including flanks.
- [S6 groups](../../figures/figure-s6/input/groups.tsv) and [placements](../../figures/figure-s6/input/placements.json) provide offsets, graph keys and candidate gaps. The extra node 110256190 begins at offset 880 on B. Both bases must remain contiguous for a match.
- [Path intervals](../../tables/_shared/input/paths.tsv) and [Table 12 CpG values](../../tables/table-12/input/cpg.tsv) supply all 8,244 internal measurements, including the 126 at B-only sites. The test uses one profile per donor and crosses 57 A profiles with 42 B profiles. The 2,394 combinations reuse the same two walks at one locus.

## Script

Run from the repository root with Python 3.11. The default check uses the standard library.

```sh
python run.py sva-links
python analyses/sva-links/test_links.py
```

[run.py](run.py) derives expected partners from the 40-base shift, checks each recorded result, then reconstructs the readout digest from the public profiles. For each A and B pair in path-table order it tests AB then BA, selecting each lane in display order and each cytosine in increasing native position. Digest rows include path names, native positions, graph keys, binary64 scores and the displayed first-minus-second difference. Recorded zeros remain numeric. The [negative controls](test_links.py) introduce a shifted-site mispair, a missed link, a spurious link, a lane-order error, a missing site, an incorrect count and an altered measurement.

### Optional rerun with the EG3 linker

To call [EG3’s linker](https://github.com/twlab/eg3/blob/48157de0fb082c424ac5072df1a84a0a91e732b7/eg-browser/src/components/pangenome/plot/linkedCpGs.ts) directly, supply a checkout at commit `48157de0fb082c424ac5072df1a84a0a91e732b7` and Node.js with `node:module.stripTypeScriptTypes` (tested on 22.16.0). The module may emit an experimental API warning. No npm packages are needed.

```sh
python analyses/sva-links/run.py --eg3 /path/to/eg3
```

[linker.mjs](linker.mjs) verifies the source checksum and runs the unmodified indexing, pinning, resolution, partner lookup and difference functions. It uses the precomputed graph addresses and internal sites, then compares the ordered digest with the original run. This checks the linker stage. Neither command reprojects the underlying graph, opens a browser, calls a live service or remaps reads.

## Output

[run.py](run.py) writes `output/sites.tsv` with 85 site rows and `output/summary.tsv` with counts by display order, source lane and site class. In the first file, `matching_gaps` counts candidate gap placements that retain a pairing. In the second, `withheld` means a missing expected match and `true_absence` means correctly leaving an unpaired site without a difference. Any disagreement stops the run.

| Result | Distinct sites | Selections |
| --- | ---: | ---: |
| Shared at the same offset | 37 | 354,312 |
| Shared at a 40-base offset | 45 | 430,920 |
| Only on B | 3 | 14,364 |

The 799,596 selections are repeated software checks. Each shared site is tested from both lanes in both orders. A B-only site is selectable only from B in each order. The cross-donor differences test software behavior and cannot establish allelic effects.
