"""Pinned msprime ancestry; explicit diploid founder-to-offspring transmission."""
import argparse
import csv
import importlib.metadata
import json
import time
from pathlib import Path

import msprime
import numpy as np


def pedigree(n, related):
    population = np.zeros(n, dtype=int)
    father = np.full(n, -1, dtype=int)
    mother = father.copy()
    if related:
        for f in range(round(n / 30)):
            i = 10 * f
            population[i:i+10] = 0
            for start, dad, mom in [(2,0,1),(6,2,4),(8,5,3)]:
                father[i+start:i+start+2] = i+dad
                mother[i+start:i+start+2] = i+mom
    founders = np.where(father < 0)[0]
    founders = np.concatenate([founders[population[founders] == p] for p in sorted(set(population))])
    return population, father, mother, founders


def common_segment(n, length, related, ped, seed):
    population, father, mother, founders = ped
    demography = msprime.Demography()
    demography.add_population(name="A", initial_size=18000 if related else 10000)
    samples = {"A": int(sum(population[founders] == 0))}
    ts = msprime.sim_ancestry(samples=samples, demography=demography, sequence_length=int(length),
                             recombination_rate=1e-8, ploidy=2, random_seed=int(seed))
    ts = msprime.sim_mutations(ts, rate=1.2e-8, model=msprime.BinaryMutationModel(), random_seed=int(seed + 1))
    if not np.array_equal(ts.tables.nodes.population[ts.samples()], np.repeat(population[founders], 2)):
        raise RuntimeError("msprime sample order differs from the founder map")
    rng = np.random.default_rng(seed + 2)
    routes = {}
    for child in np.where(father >= 0)[0]:
        routes[child] = [(int(rng.integers(2)), np.sort(rng.uniform(0, length, rng.poisson(length * 1e-8))))
                         for _ in range(2)]
    children = np.where(father >= 0)[0]
    grand = (father[father[children]] >= 0) | (father[mother[children]] >= 0)
    generations = [np.flatnonzero(a) for a in (~grand, grand) if a.any()]
    pat = np.array([routes[c][0][0] for c in children], dtype=int)
    mat = np.array([routes[c][1][0] for c in children], dtype=int)
    events = sorted((float(pos), index, parent) for index, child in enumerate(children)
                    for parent in (0, 1) for pos in routes[child][parent][1])
    event = 0
    rows, positions = [], []
    for variant in ts.variants():
        if len(variant.alleles) != 2:
            continue
        if not related:
            g = variant.genotypes[0::2] + variant.genotypes[1::2]
            ac = int(g.sum())
            if min(ac, 2*n-ac) >= max(10, .1*n) and g.min()!=g.max():
                rows.append(g)
                positions.append(int(variant.site.position)+1)
            continue
        h = np.zeros((n, 2), dtype=np.int8)
        h[founders, :] = variant.genotypes.reshape(len(founders), 2)
        position = variant.site.position
        while event < len(events) and events[event][0] <= position:
            _, index, parent = events[event]
            (pat if parent == 0 else mat)[index] ^= 1
            event += 1
        for ix in generations:
            c = children[ix]
            h[c, 0] = h[father[c], pat[ix]]
            h[c, 1] = h[mother[c], mat[ix]]
        g = h.sum(axis=1, dtype=np.int8)
        ac = int(g.sum())
        mac = min(ac, 2 * n - ac)
        if mac >= 10 and mac / (2 * n) >= .05 and np.var(g) > 0:
            rows.append(g)
            positions.append(int(position) + 1)
    if not rows:
        raise RuntimeError("No common variants survived the prespecified QC")
    return np.asarray(positions), np.stack(rows, axis=1)


def write_matrix(matrix, path):
    with path.open("wb") as f:
        for i in range(0, matrix.shape[1], 128):
            np.asarray(matrix[:, i:i + 128], dtype="<i4").ravel(order="F").tofile(f)


def generate(args):
    started = time.perf_counter()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    marker_file = out / "genetics.json"
    requested = vars(args).copy()
    if marker_file.exists():
        existing = json.loads(marker_file.read_text())
        if existing["requested"] != requested:
            raise RuntimeError("Genetic simulation configuration changed")
        return
    related = args.scenario == "kinship"
    ped = pedigree(args.subjects, related)
    rng = np.random.default_rng(args.seed)
    nchr = min(22, max(1, args.genes // 50))
    genes_per_chr = np.full(nchr, args.genes // nchr)
    genes_per_chr[:args.genes % nchr] += 1
    genes, cis, widths = [], [], []
    population, father, mother, founders = ped
    mendelian_errors = 0
    catalog = (out / "G.bin").open("wb")
    marker_out = (out / "markers.tsv").open("w", newline="")
    ld_out = (out / "ld_adjacent.tsv").open("w", newline="")
    markers = csv.writer(marker_out, delimiter="\t")
    ld_rows = csv.writer(ld_out, delimiter="\t")
    markers.writerow(["snp_id","chr","pos","af","maf"])
    ld_rows.writerow(["chr","distance_bp","r2"])
    offset = 0

    for chrom in range(1, nchr + 1):
        length = int(max(5e6, genes_per_chr[chrom - 1] * 100000 + 2e6))
        pos, g = common_segment(args.subjects, length, related, ped, args.seed + 100 * chrom)
        desired = max(args.target_snps * 2, round(length * args.target_snps / 2e6))
        if g.shape[1] < desired:
            raise RuntimeError(f"Insufficient variants at chromosome {chrom}: {g.shape[1]} < {desired}")
        keep = np.sort(rng.choice(g.shape[1], desired, replace=False))
        pos, g = pos[keep], g[:, keep]
        tss = np.linspace(1000001, length - 1000001, genes_per_chr[chrom - 1]).astype(int)
        for t in tss:
            idx = np.where(np.abs(pos - t) <= 1000000)[0]
            if len(idx) < 4:
                raise RuntimeError("A cis window has fewer than four QC variants")
            genes.append([f"gene{len(genes)+1}", chrom, int(t)])
            cis.append((idx[0]+offset+1,idx[-1]+offset+1))
            widths.append(len(idx))
        for start in range(0, len(pos)-1, 512):
            chunk = g[:, start:start+513].astype(float)
            chunk -= chunk.mean(axis=0)
            chunk /= chunk.std(axis=0)
            r2 = np.mean(chunk[:,:-1]*chunk[:,1:],axis=0)**2
            ld_rows.writerows((chrom,int(d),float(v)) for d,v in zip(np.diff(pos[start:start+513]),r2))
        afs = g.mean(axis=0)/2
        markers.writerows((f"snp{offset+j+1}",chrom,int(t),float(a),float(min(a,1-a)))
                          for j,(t,a) in enumerate(zip(pos,afs)))
        for child in np.where(father >= 0)[0]:
            f,m,c = g[father[child]], g[mother[child]], g[child]
            minimum = (f==2).astype(int)+(m==2).astype(int)
            maximum = (f>0).astype(int)+(m>0).astype(int)
            mendelian_errors += int(((c<minimum)|(c>maximum)).sum())
        for start in range(0,len(pos),128):
            np.asarray(g[:,start:start+128],dtype="<i4").ravel(order="F").tofile(catalog)
        offset += len(pos)
        print("Genetics chromosome", chrom, "variants", len(pos), flush=True)
        del g, chunk
    catalog.close()
    marker_out.close()
    ld_out.close()
    bg_blocks = []
    available = 0
    segment = 0
    while available < args.background:
        segment += 1
        _, g = common_segment(args.subjects, 5_000_000, related, ped, args.seed + 5000 + segment * 100)
        want = min(args.background - available, g.shape[1], 2500 if related else args.background)
        use = np.sort(rng.choice(g.shape[1], want, replace=False))
        bg_blocks.append(g[:, use])
        available += want
    background = np.concatenate(bg_blocks, axis=1)

    write_matrix(background, out / "background.bin")
    if mendelian_errors:
        raise RuntimeError("Mendelian transmission failed")
    for name, header, rows in [
        ("genes.tsv", ["gene_id","chr","tss"], genes),
        ("pedigree.tsv", ["sample_id","population","father","mother"],
         [[f"S{i+1}", int(population[i]), int(father[i]+1), int(mother[i]+1)] for i in range(args.subjects)])]:
        with (out / name).open("w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(header)
            w.writerows(rows)
    np.savetxt(out/"cis_ranges.tsv",cis,fmt="%d",delimiter="\t")
    metadata = dict(requested=requested, n_subjects=args.subjects, n_snps=offset,
                    n_background=background.shape[1], chromosomes=nchr,
                    genotype_shape=[args.subjects,offset], founder_Ne=18000 if related else 10000, background_shape=list(background.shape),
                    cis_window_bp=1000000, actual_cis_min=min(widths),
                    actual_cis_median=float(np.median(list(widths))), actual_cis_max=max(widths),
                    family_individuals=int(np.unique(np.r_[np.where(father>=0)[0],father[father>=0],mother[mother>=0]]).size), n_children=int(sum(father>=0)),
                    mendelian_errors=mendelian_errors, recombination_rate=1e-8,
                    mutation_rate=1.2e-8, variant_QC="biallelic, MAC>=10, MAF>=0.05",
                    sample_order="S1..Sn; parents precede children", coordinate_base=1, Gaussian_expression=True,
                    msprime=importlib.metadata.version("msprime"), tskit=importlib.metadata.version("tskit"),
                    elapsed_sec=time.perf_counter()-started)
    marker_file.write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--scenario", choices=["subject_ri","kinship","lowrank"], required=True)
    p.add_argument("--subjects", type=int, required=True)
    p.add_argument("--genes", type=int, required=True)
    p.add_argument("--target-snps", type=int, required=True)
    p.add_argument("--background", type=int, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--out", required=True)
    generate(p.parse_args())
