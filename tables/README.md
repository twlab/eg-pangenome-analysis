# Supplementary tables

Each directory contains its analysis, a guide and the UTF-8 table from the supplement. All 13 scripts run offline with Python 3.11. Table 8 also uses NumPy. To regenerate a single table from this directory, run `python table-08/run.py` with the desired table number.

| Table | Analysis | Display data |
| --- | --- | --- |
| [1](table-01/) | Cross-length comparisons at matched loci | [TSV](table-01/reference.tsv) |
| [2](table-02/) | Verified HPRC release 2 accessions | [TSV](table-02/reference.tsv) |
| [3](table-03/) | Availability of matched CpG observations | [TSV](table-03/reference.tsv) |
| [4](table-04/) | Accessibility on intervals measured by both platforms | [TSV](table-04/reference.tsv) |
| [5](table-05/) | Kinnex records by insertion length at MICB | [TSV](table-05/reference.tsv) |
| [6](table-06/) | Live S3 requests at the MICB benchmark interval | [TSV](table-06/reference.tsv) |
| [7](table-07/) | Initial comparison of six insertion loci | [TSV](table-07/reference.tsv) |
| [8](table-08/) | Signed regional differences and absolute differences on common panels | [TSV](table-08/reference.tsv) |
| [9](table-09/) | Browser checks for the two donor matrices in Fig. 2 | [TSV](table-09/reference.tsv) |
| [10](table-10/) | Graph and signal tasks in the tested browser configurations | [TSV](table-10/reference.tsv) |
| [11](table-11/) | The same 178-bp insertion under two graph placements | [TSV](table-11/reference.tsv) |
| [12](table-12/) | Assay summaries across equivalent insertion boundaries | [TSV](table-12/reference.tsv) |
| [13](table-13/) | Error reduction before and after restricting the CpG set | [TSV](table-13/reference.tsv) |

## Reproduce and check all tables

Run from this directory in a POSIX shell.

```sh
for script in table-*/run.py; do
    python "$script" || exit 1
done
```

Each script writes its own `output/table.tsv`. The [shared writer](_shared/__init__.py) compares the generated header and all data cells with the local `reference.tsv` and exits with an error on a mismatch. Keep the `_shared` directory alongside the numbered directories.

## Shared inputs and scope

- [paths.tsv](_shared/input/paths.tsv) gives 3,980 selected donor paths across 88 loci. The initial and additional panels use distinct donors at a given locus. Donors may recur elsewhere. The locus label identifies the preceding GRCh38 base, one-based. Native intervals use zero-based starts and exclusive ends. The signed `lo` and `hi` bounds include both endpoints and describe sequence-equivalent placements relative to the graph cut.
- [matched.tsv](_shared/input/matched.tsv) gives 72,555 site observations, keyed by locus, path and graph CpG. The native C position is one-based. A measured zero contributes to the analysis. A blank percentage requires a missing or unavailable status. Tables 1, 3 and 13 use these matched sites. Table 12 uses the wider union of sites at all placements.
- Inputs are derived from HPRC release 2 graph paths, assembly catalogs, native assay measurements and archived browser observations. The scripts begin after graph discovery, path selection, site matching and identification of equivalent boundaries. Tables 6, 9 and 10 use recorded browser sessions. Table 10 preserves qualitative observations and checks the available numerical evidence separately.
