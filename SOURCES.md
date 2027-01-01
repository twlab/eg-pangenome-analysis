# Data sources and browser versions

The scripts start from saved measurements, analysis summaries and browser captures. Each figure or table README identifies its inputs and the calculations repeated offline. The upstream workflow below explains how the study obtained those inputs.

## Public resources

| Source | Study input |
| --- | --- |
| [HPRC pangenome resources](https://github.com/human-pangenomics/hpp_pangenome_resources) | Release 2 Minigraph–Cactus v2.1 on GRCh38, [GBZ-base database](https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.gbz.db) and matching [WashU path index, format 2](https://washu-track-host.s3.amazonaws.com/public/hg38/pangenome/hprc/v2.1/a5d9a9ec9f4e/f2-4a39f72e897c/hprc-v2.1-mc-grch38.pathindex.db). The [indexer](https://github.com/twlab/gbz-pathindex) stores checkpoints in both path orientations. |
| [HPRC release 2 assembly manifest](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/2a7e3a5b1ca10454762699176b1a0a1027ccbf21/data_tables/assemblies_release2_v1.0.index.csv) | The [correction notice](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/README.md#known-issues) and [corrected GenArk catalog](https://github.com/twlab/eg3-genomes/blob/166f3d42bba7359d2bf35da77ca1bdba980bc51b/source/hubs/genark.json) identify the phase-specific assemblies. [Table 2](tables/table-02/) checks all 518 versioned contig names and lengths across the six affected accessions for HG01978, HG02257 and HG03516. |
| [UCSC GenArk](https://hgdownload.soe.ucsc.edu/hubs/) | Assembly twoBit sequences and full-resolution ONT methylation percentages in `contrib/hprc2annot/methylation.bw`. [Figure S5 track identities](figures/figure-s5/input/identity.tsv) give example accession-specific URLs and ETags. |
| [HPRC Epigenome](https://registry.opendata.aws/hprc-epigenome/) | The [track manifest](https://epigenome.humanpangenome.org/data/tracks.tsv) lists pairwise GenomeAlign records, ONT and PacBio Fiber-seq accessibility, and strand-specific Kinnex RNA tracks. The study used a 31 December 2026 snapshot. |
| [UCSC Genome Browser API](https://genome.ucsc.edu/goldenPath/help/api.html) and [Dfam](https://dfam.org/help/api) | Native RepeatMasker blocks and repeat consensus alignments for [Figure S5](figures/figure-s5/) and [Figure S6](figures/figure-s6/). The AluYb8 consensus accession was `DF000000055.4`. |

We thank the Human Pangenome Reference Consortium (BioProject PRJNA730823) and the National Human Genome Research Institute for supporting this resource. See the [HPRC data-use guidance](https://humanpangenome.org/data-use/) and [release information](https://humanpangenome.org/data/).

### SHA-256 digests of the study inputs

```text
a5d9a9ec9f4e56f553741de8b5baf9538ef2d7e4a17493f596b145df97c8e8dd  hprc-v2.1-mc-grch38.gbz.db
4a39f72e897c3383cbc1af584ffa9a7b6072cc221e5a6ec84805e876cf3b8c0a  hprc-v2.1-mc-grch38.pathindex.db
4739ba560b48192ef6b185a0505969de88321f473746d14cb3dcd5489cf75e37  tracks.tsv
```

## From graph paths to measurements

1. **Locate the interval.** A junction label gives the preceding one-based GRCh38 base. Follow the oriented nodes between flanking anchors and accumulate path lengths to recover each native interval. Sequence and signal queries use zero-based, half-open coordinates. For example, the MICB insertion after chr6 base 31,498,631 on HG00438 haplotype 1 spans `CM089172.1` positions 31,450,347–31,450,524 inclusive, or `[31450346, 31450524)`. [Figure 1](figures/figure-1/) and [Table 11](tables/table-11/) compare boundary placements.
2. **Verify the assembly.** Match sample, phase, versioned contig and length to the assembly and track key. Check graph sequence against native twoBit sequence, ignoring masking case. Keep the graph phase label when correcting the assembly lookup. Phase labels alone do not identify parental origin.
3. **Match sites and read scores.** The analysis pairs both bases of a CpG using ordered, oriented node identifiers and one-based offsets, including sites crossing node boundaries. Read the unaggregated percentage at the native cytosine. Fields such as `inserted_C0` are zero-based, while browser exports labeled `1based` are one-based. Preserve measured zeros and distinguish missing records, unavailable tracks and absent partners. [Table 3](tables/table-03/) summarizes availability. These percentages carry no read counts.
4. **Summarize signals.** For [Figure S2](figures/figure-s2/), clip accessibility intervals to the insertion and weight each recorded percentage by the overlap in bases. For [Figure S3](figures/figure-s3/), retain the lowest overlapping RNA record start before clipping. For [Figure 2](figures/figure-2/) and [Figure S9](figures/figure-s9/), subtract the direct-path percentage from the insertion-path percentage within each donor. Average sites within donors before pooling regional estimates.

## Boundary and site checks

- [Figure 1d](figures/figure-1/) and [Table 12](tables/table-12/) use the same measurement and placement tables. The scripts enumerate every integer shift between the supplied endpoints. A separate integer calculation checks the thresholds. The endpoints were determined from DNA before archiving. This package verifies the calculations conditional on those bounds.
- [Figure S10](figures/figure-s10/) uses the alignment eligibility and native CpG assignments previously supplied with Figure 1. It records all attempts, including those that lacked a usable path.
- The [SVA audit](analyses/sva-links/) checks the recorded site links and ordered readout digest against public offsets, graph addresses and scores. Its optional EG3 rerun begins with those addresses. The original graph traversal and measurements are upstream inputs.

## EG3 revisions by task

| Task | Recorded software |
| --- | --- |
| Graph extraction and native track export | The eight-locus analysis used [reader 715115d](https://github.com/twlab/eg3/commit/715115d8e093378aac92abda023457aa9a583cf1). The [PTPRN2 export](figures/figure-s7/input/chr7.tsv) used [716a7f9](https://github.com/twlab/eg3/commit/716a7f9c76d309cb50be5158cb9d14fbbf9216d1). |
| [Figure S4](figures/figure-s4/) and [Table 6](tables/table-06/) | [Sequential reader 36dd364](https://github.com/twlab/eg3/tree/36dd364f0aec4bd489a47b872dcbe4fc104ee15e) and [parallel reader 4c3526a](https://github.com/twlab/eg3/tree/4c3526afe5a3d9842456a5cbe63bb4e21ed9a844). Local replay used the parallel reader. |
| Main figure captures | Panels 1a and 2a combined [pinning 76be0b6](https://github.com/twlab/eg3/commit/76be0b6e09368d3ff0fe60b69959a7f55eb555e8) with [navigation e859181](https://github.com/twlab/eg3/commit/e8591819b44a018edd0f148ddb9b6f23c2c54ac9). Panel 1c used [boundary viewer 48157de](https://github.com/twlab/eg3/tree/48157de0fb082c424ac5072df1a84a0a91e732b7). |
| [Figure S6](figures/figure-s6/) site linking | The offline replay used [EG3 48157de](https://github.com/twlab/eg3/tree/48157de0fb082c424ac5072df1a84a0a91e732b7) at GRCh38 chr20:5,287,271–5,288,270. The optional linker rerun checks the TypeScript file by SHA-256 before loading it. |
| [Table 9](tables/table-09/) and chromosome 5 replay | EG3 Full 64.11.0 development build 1798791601050 combined the pinning revision with [layout update 1de3acb](https://github.com/twlab/eg3/commit/1de3acbf66d3f0e75d48be5fdc358daa93142d11). Chrome 159.0.8154.113 tested both lane orders. The browser subtracts the second lane from the first. |

The [EG3 source](https://github.com/twlab/eg3/tree/ea711e4343680bce8d3d2ec6ae54a5c2d56339a9) and [illustrated tutorial](https://github.com/twlab/eg-pangenome-demo) provide implementation and usage details. [Table 10](tables/table-10/) describes the tested browser configurations.

## Reuse and limits

The repository omits full graph and index databases, source tracks, raw genomic byte ranges and compiled browser builds. Exact upstream replay requires the matching file versions, assembly mappings and software. Public listings and services can change. The browser checks use the same biological measurements as the analysis. They test implementation agreement at the selected loci.

Follow each provider’s data-use, attribution and redistribution terms when obtaining or sharing upstream material. This repository does not grant additional rights to third-party data or software.
