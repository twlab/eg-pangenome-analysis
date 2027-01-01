"""Match every phase-labeled contig to versioned accession catalogs."""
from collections import defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _shared import publish, read, require


def catalog(file, keys):
    groups = defaultdict(dict)
    for r in read(HERE / "input" / file):
        key = tuple(r[k] for k in keys)
        require(r["contig"] not in groups[key], f"Duplicate contig in {key}")
        groups[key][r["contig"]] = int(r["length"])
    return groups


def main():
    haps = catalog("haplotypes.tsv", ("sample", "haplotype"))
    assemblies = catalog("genark.tsv", ("accession",))
    require(assemblies == catalog("ncbi.tsv", ("accession",)), "Catalogs disagree")
    rows = []
    for sample in sorted({key[0] for key in haps}):
        line = [sample]
        for phase in ("1", "2"):
            contigs = haps[sample, phase]
            matches = [acc for (acc,), sizes in assemblies.items() if sizes == contigs]
            require(len(matches) == 1, f"No unique match for {sample}#{phase}")
            accession = matches[0]
            assemblies.pop((accession,))
            line.extend([accession, len(contigs)])
        rows.append(line)
    require(not assemblies, "Unmatched accession")
    publish(HERE, ["Sample", "Haplotype 1", "Contigs 1", "Haplotype 2", "Contigs 2"], rows)


if __name__ == "__main__":
    main()
