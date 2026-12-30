import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import numpy as np


MODES = {
    "onek_pseudobulk": ("OneK1K_CD4_NC", 22, "onek", "subject_ri", 463496, 980),
    "onek_cell": ("OneK1K_CD4_NC", 22, "onek", "subject_ri", 463496, 980),
    "onek_cell_pilot": ("OneK1K_CD4_NC", 22, "onek", "subject_ri", 463496, 980),
    "ratgtex": ("RatGTEx_Liver", 20, "ratgtex", "kinship", 411, 411),
    "geuvadis": ("GEUVADIS", 22, "geuvadis", "lowrank", 421, 421),
}
NATIVE_COLS = ("gene_id", "n_cis", "beta_shape1", "beta_shape2", "effective_df", "lead_snp",
               "distance", "lead_p", "beta", "empirical_p", "beta_p")
NOMINAL_COLS = ("gene_id", "snp_id", "distance_bp", "correlation", "nominal_snp_p", "beta")


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, delimiter="\t"):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_rows(path, data, columns):
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=columns)
        w.writeheader()
        w.writerows(data)
    temp.replace(path)


def chrom(value):
    return str(int(str(value).lower().removeprefix("chr")))


def load(directory, mode, chromosome):
    require((directory / "CONVERSION_COMPLETE").is_file(), f"Incomplete {directory}")
    _, _, _, scenario, want_n, want_m = MODES[mode]
    meta = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    require((meta["schema"], meta["scenario"], meta["dtype"], meta["endian"], meta["order"]) ==
            ("lmm-real-v1", scenario, "float64", "little", "F"), f"Wrong inputs: {directory}")
    require(meta["cis_window_bp"] == 1000000, "Expected +/-1 Mb from the original analysis")
    genes, markers, samples = (rows(directory / f"{f}.tsv") for f in ("genes", "markers", "samples"))
    samples_id = tuple(s["sample_id"] for s in samples)
    n, ng = meta["dims"]["Y"]
    m, ns = meta["dims"]["G"]
    require(len(samples_id) == n and (n, m) == (want_n, want_m), f"Unexpected cohort size in {directory}: {(n, m)}")
    require(ng == len(genes) == len(meta["cis"]) and ns == len(markers), "Gene/SNP dimensions differ")
    for f in ("X", "Y", "G"):
        require((directory / f"{f}.bin").stat().st_size == 8 * int(np.prod(meta["dims"][f], dtype=np.int64)),
                f"Truncated {f}.bin in {directory}")
    require(meta["dims"]["X"][0] == n and len(meta["x_names"]) == meta["dims"]["X"][1], "Invalid X dimensions")
    require(len(set(samples_id)) == n and len({g["gene_id"] for g in genes}) == ng and
            len({g["snp_id"] for g in markers}) == ns, "Duplicate identifiers")
    require(all(chrom(g["chr"]) == str(chromosome) for g in genes) and
            all(chrom(g["chr"]) == str(chromosome) for g in markers), "Unexpected chromosome")
    if scenario == "subject_ri":
        subject = np.asarray(meta["subject"], dtype=int)
        donors = tuple(d["sampleid"] for d in rows(directory / "donors.tsv"))
        require(len(subject) == n and subject.min() >= 0 and subject.max() < m and len(set(donors)) == m,
                "Invalid cell-to-donor mapping")
        require(np.array_equal(np.bincount(subject, minlength=m), meta["counts"]) and
                min(meta["counts"]) > 0 and all(donors[j] == s["donor_id"] for j, s in zip(subject, samples)),
                "Cell/donor rows do not match genotype rows")
    else:
        subject = np.arange(n)
        donors = samples_id
    return meta, genes, markers, samples_id, donors, subject


def plan(args):
    prefix, last, ref, _, _, _ = MODES[args.mode]
    reference = args.reference or Path(__file__).with_name(f"reference_{ref}.csv")
    refdata = rows(reference, ",")
    expected = {x["gene_id"]: int(x["n_snps_tested"]) for x in refdata}
    require(len(expected) == len(refdata) > 0, "Duplicate or empty LMM reference")
    jobs, seen, cohort = [], set(), None
    for c in ([22] if args.mode == "onek_cell_pilot" else range(1, last + 1)):
        directory = args.input / f"{prefix}_chr{c}"
        meta, genes, _, obs, donors, _ = load(directory, args.mode, c)
        current = (obs, donors)
        if cohort is None:
            cohort = current
        else:
            require(cohort == current, f"Original cohort/order differs across chromosomes: {directory}")
        kept = sorted((i for i, g in enumerate(genes) if g["gene_id"] in expected),
                      key=lambda i: (int(genes[i]["center"]), genes[i]["gene_id"]))
        require(kept, f"No LMM genes in {directory}")
        if args.mode == "onek_cell_pilot":
            by_size = sorted(kept, key=lambda i: len(meta["cis"][i]))
            kept = [by_size[len(by_size) // 2]]
        batch, variants = [], set()
        for i in kept:
            g = genes[i]["gene_id"]
            subset = set(meta["cis"][i])
            require(g not in seen and len(subset) == len(meta["cis"][i]) == expected[g] and
                    min(subset) >= 0 and max(subset) < meta["dims"]["G"][1], f"Candidate SNP count mismatch for {g}")
            if args.mode == "onek_cell" and batch and (len(variants | subset) > args.snps_per_tile or len(batch) >= 30):
                jobs.append(dict(directory=str(directory), chr=c, genes=batch, snps=len(variants)))
                batch, variants = [], set()
            seen.add(g)
            batch.append(i)
            variants.update(subset)
        if batch:
            jobs.append(dict(directory=str(directory), chr=c, genes=batch, snps=len(variants)))
    if args.mode != "onek_cell_pilot":
        require(seen == set(expected), f"Only {len(seen)} of {len(expected)} LMM-tested genes matched")
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / "plan.json"
    require(not path.exists(), f"Use a new output directory; refusing to replace {path}")
    path.write_text(json.dumps(dict(mode=args.mode, reference=str(reference.resolve()), jobs=jobs,
                                    save_nominal=args.save_nominal,
                                    B=20 if args.mode == "onek_cell_pilot" else 1000)), encoding="utf-8")
    print(len(jobs))


def gzip_write(path, fn):
    with path.open("wb") as file:
        p = subprocess.Popen([os.environ.get("BGZIP", "bgzip"), "-c"], stdin=subprocess.PIPE, stdout=file,
                             text=True, encoding="ascii")
        try:
            with p.stdin as stream:
                fn(stream)
        except BaseException:
            p.kill()
            p.wait()
            raise
        require(p.wait() == 0, f"bgzip failed for {path}")


def run_task(args):
    start, started_utc = perf_counter(), utc_now()
    project = json.loads((args.out / "plan.json").read_text(encoding="utf-8"))
    require(1 <= args.task <= len(project["jobs"]), "Invalid task ID")
    job = project["jobs"][args.task - 1]
    mode = project["mode"]
    directory = Path(job["directory"])
    meta, genes, markers, obs, donors, subject = load(directory, mode, job["chr"])
    done = args.out / f"task{args.task:05d}.csv"
    timing_path = args.out / f"time{args.task:05d}.csv"
    if done.is_file():
        require(timing_path.is_file(), f"Missing stage timings for {done}; use a new v2 output directory")
        return
    get = lambda f: np.memmap(directory / f"{f}.bin", shape=tuple(meta["dims"][f]), order="F", dtype="<f8", mode="r")
    Y, G, X = (get(f) for f in ("Y", "G", "X"))
    is_pb = mode == "onek_pseudobulk"
    is_cell = mode.startswith("onek_cell")
    count = np.bincount(subject)
    sample_n = len(donors) if is_pb else len(obs)
    names = [f"S{i + 1}" for i in range(sample_n)]
    map_g = subject if is_cell else slice(None)

    def pheno(values):
        require(np.isfinite(values).all(), "Nonfinite expression/covariate")
        return np.bincount(subject, weights=values) / count if is_pb else values

    keep, skip = [], []
    for j in job["genes"]:
        (keep if np.ptp(pheno(Y[:, j])) > 1e-10 else skip).append(j)
    c = str(job["chr"])
    def base(j, status):
        return {"gene_id": genes[j]["gene_id"], "chromosome": c, "n_samples": sample_n,
                "n_cis_expected": len(meta["cis"][j]), "status": status}

    result = [base(j, "constant_expression") for j in skip]
    prepare, permutation, nominal_scan, nominal_write = None, 0.0, 0.0, 0.0
    if keep:
        union = sorted({k for j in keep for k in meta["cis"][j]}, key=lambda k: (int(markers[k]["pos"]), k))
        pos = np.array([int(markers[k]["pos"]) for k in union])
        win = meta["cis_window_bp"]
        for j in keep:
            center = int(genes[j]["center"])
            require(center > 0 and set(union[np.searchsorted(pos, center - win):np.searchsorted(pos, center + win, side="right")]) ==
                    set(meta["cis"][j]), f"FastQTL window does not equal original for {genes[j]['gene_id']}")

        def vcf(stream):
            stream.write('##fileformat=VCFv4.2\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">\n')
            stream.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names]) + "\n")
            for k in union:
                m = markers[k]
                dosage = G[:, k]
                require(np.isfinite(dosage).all() and dosage.min() >= 0 and dosage.max() <= 2 and np.ptp(dosage) > 0,
                        f"Invalid original dosage for {m['snp_id']}")
                values = np.char.mod("%.8g", dosage)
                stream.write("\t".join([c, m["pos"], m["snp_id"], m["ref"], m["alt"], ".", "PASS", ".", "DS", *values[map_g]]) + "\n")

        def bed(stream):
            stream.write("\t".join(["#chr", "start", "end", "gene_id", *names]) + "\n")
            for j in keep:
                g = genes[j]
                stream.write(f"{c}\t{int(g['center']) - 1}\t{g['center']}\t{g['gene_id']}\t")
                stream.write("\t".join(np.char.mod("%.9g", pheno(Y[:, j]))) + "\n")

        scratch = os.environ.get("FASTQTL_TMPDIR") or os.environ.get("SLURM_TMPDIR") or str(args.out)
        with tempfile.TemporaryDirectory(dir=scratch, prefix="fastqtl-") as temp:
            t = Path(temp)
            vcf_gz, bed_gz, cov = t / "variants.vcf.gz", t / "expression.bed.gz", t / "cov.tsv"
            gzip_write(vcf_gz, vcf)
            gzip_write(bed_gz, bed)
            for path, kind in ((vcf_gz, "vcf"), (bed_gz, "bed")):
                subprocess.run([os.environ.get("TABIX", "tabix"), "-p", kind, str(path)], check=True)
            cmd = [os.environ.get("FASTQTL", "fastQTL"), "--vcf", str(vcf_gz), "--bed", str(bed_gz),
                   "--region", c, "--window", str(win), "--seed", str(12082026 + args.task)]
            require(np.allclose(X[:, 0], 1), "Original X must start with its intercept")
            kept_cov = []
            with cov.open("w", encoding="ascii", newline="\n") as stream:
                stream.write("\t".join(["id", *names]) + "\n")
                orth = [np.full(sample_n, 1 / np.sqrt(sample_n))]
                for j, name in enumerate(meta["x_names"][1:], 1):
                    x = pheno(X[:, j])
                    v = x.copy()
                    for u in orth:
                        v -= u * np.dot(u, v)
                    norm = np.linalg.norm(v)
                    if norm <= 1e-9 * max(1, np.linalg.norm(x)):
                        require(is_pb, f"Unexpected collinear original covariate: {name}")
                        continue
                    orth.append(v / norm)
                    kept_cov.append(name)
                    stream.write("\t".join([f"cov{j}", *np.char.mod("%.9g", x)]) + "\n")
            if kept_cov:
                cmd.extend(["--cov", str(cov)])
            before_native = perf_counter()
            prepare = before_native - start
            with (args.out / f"native{args.task:05d}.log").open("w", encoding="utf-8") as log:
                subprocess.run(cmd + ["--permute", str(project["B"]), "--out", str(t / "native.txt")],
                               check=True, stdout=log, stderr=subprocess.STDOUT)
            permutation = perf_counter() - before_native
            native = {}
            for line in (t / "native.txt").read_text(encoding="ascii").splitlines():
                fields = line.split()
                require(len(fields) == len(NATIVE_COLS) and fields[0] not in native, "Invalid FastQTL output")
                native[fields[0]] = dict(zip(NATIVE_COLS[1:], fields[1:]))
            require(set(native) == {genes[j]["gene_id"] for j in keep}, "Unexpected native gene set")
            for j in keep:
                row = base(j, "ok")
                fit = native[row["gene_id"]]
                require(int(fit["n_cis"]) == row["n_cis_expected"] and 0 <= float(fit["beta_p"]) <= 1 and
                        fit["lead_snp"] in {markers[k]["snp_id"] for k in meta["cis"][j]},
                        f"FastQTL changed candidate count or failed Beta fit for {row['gene_id']}")
                result.append(row | fit)
            if project.get("save_nominal", False):
                native_nominal = t / "nominal.txt"
                then = perf_counter()
                with (args.out / f"nominal{args.task:05d}.log").open("w", encoding="utf-8") as log:
                    subprocess.run(cmd + ["--threshold", "1", "--out", str(native_nominal)],
                                   check=True, stdout=log, stderr=subprocess.STDOUT)
                nominal_scan = perf_counter() - then
                then = perf_counter()
                nominal_path = args.out / f"nominal{args.task:05d}.tsv.gz"
                temp_path = nominal_path.with_suffix(".tmp")
                offsets = {genes[j]["gene_id"]: j for j in keep}
                current_gene, remaining = None, set()
                with native_nominal.open(encoding="ascii") as raw, gzip.open(temp_path, "wt", encoding="utf-8") as dst:
                    dst.write("\t".join(NOMINAL_COLS) + "\n")
                    for line in raw:
                        fields = line.split()
                        require(len(fields) == len(NOMINAL_COLS) and 0 <= float(fields[4]) <= 1,
                                "FastQTL produced invalid native nominal output")
                        if fields[0] != current_gene:
                            require(not remaining and fields[0] in offsets, "Missing or unordered nominal gene-SNP pairs")
                            current_gene = fields[0]
                            remaining = {markers[k]["snp_id"] for k in meta["cis"][offsets.pop(current_gene)]}
                        require(fields[1] in remaining, "Unexpected or duplicate nominal gene-SNP pair")
                        remaining.remove(fields[1])
                        dst.write("\t".join(fields) + "\n")
                require(not remaining and not offsets, "Missing nominal gene-SNP pairs")
                temp_path.replace(nominal_path)
                nominal_write = perf_counter() - then
    elapsed = perf_counter() - start
    if prepare is None:
        prepare = elapsed
    timing = dict(task=args.task, chromosome=c, mode=mode, n_samples=sample_n, n_genes_planned=len(job["genes"]),
                  n_genes_tested=len(keep), n_cis_tested=sum(len(meta["cis"][j]) for j in keep),
                  started_utc=started_utc, finished_utc=utc_now(), input_prepare_seconds=prepare,
                  permutation_seconds=permutation, nominal_scan_seconds=nominal_scan,
                  nominal_compress_seconds=nominal_write,
                  other_seconds=max(0.0, elapsed - prepare - permutation - nominal_scan - nominal_write),
                  task_elapsed_seconds=elapsed, slurm_job_id=os.getenv("SLURM_JOB_ID", ""),
                  slurm_array_job_id=os.getenv("SLURM_ARRAY_JOB_ID", ""))
    write_rows(timing_path, [timing], tuple(timing))
    write_rows(done, result, ("gene_id", "chromosome", "n_samples", "n_cis_expected", "status", *NATIVE_COLS[1:]))


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("plan")
    a.add_argument("mode", choices=MODES)
    a.add_argument("input", type=lambda v: Path(v).resolve())
    a.add_argument("out", type=lambda v: Path(v).resolve())
    a.add_argument("--reference", type=Path)
    a.add_argument("--snps-per-tile", type=int, default=6000)
    a.add_argument("--save-nominal", action="store_true")
    a = sub.add_parser("run")
    a.add_argument("out", type=Path)
    a.add_argument("task", type=int)
    args = p.parse_args()
    (plan if args.command == "plan" else run_task)(args)


if __name__ == "__main__":
    main()
