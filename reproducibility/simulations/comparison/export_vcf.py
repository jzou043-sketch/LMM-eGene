"""Export the frozen simulated sample-level dosage matrix as biallelic GT VCF."""
import argparse
from pathlib import Path
import numpy as np


def export(data, output, subjects):
    data, output = Path(data), Path(output)
    markers = np.genfromtxt(data / "markers.tsv", delimiter="\t", names=True,
                            dtype=None, encoding="utf-8")
    g = np.memmap(data / "G.bin", mode="r", dtype="<i4", shape=(subjects, len(markers)), order="F")
    alleles = np.array(["0/0", "0/1", "1/1"])
    samples = [f"S{i+1}" for i in range(subjects)]
    with output.open("w", newline="\n") as f:
        f.write("##fileformat=VCFv4.2\n")
        for chrom in sorted(set(markers["chr"])):
            length = int(max(markers["pos"][markers["chr"] == chrom]) + 1000001)
            f.write(f"##contig=<ID={chrom},length={length}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + samples) + "\n")
        for j, marker in enumerate(markers):
            v = g[:, j]
            if np.any((v < 0) | (v > 2)):
                raise ValueError("Invalid simulated genotype")
            f.write("\t".join([str(marker["chr"]), str(marker["pos"]), marker["snp_id"],
                                "A", "C", ".", "PASS", ".", "GT"] + alleles[v].tolist()) + "\n")
            if (j+1) % 10000 == 0:
                print(f"VCF export {j+1:,}/{len(markers):,} SNPs", flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",required=True);p.add_argument("--out",required=True);p.add_argument("--subjects",required=True,type=int)
    a=p.parse_args();export(a.data,a.out,a.subjects)
