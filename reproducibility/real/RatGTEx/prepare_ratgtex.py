"""Strict, streaming RatGTEx v4 Liver conversion; never runs downloads."""
import argparse
from collections import Counter, deque
import csv
import gzip
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

AUTOSOMES = tuple(range(1, 21))


def chrom_number(value):
    value = str(value)
    if value.lower().startswith("chr"):
        value = value[3:]
    return int(value) if value.isdigit() and int(value) in AUTOSOMES else None


def open_text(path):
    return gzip.open(path, "rt", newline="") if str(path).endswith(".gz") else open(path, newline="")


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_binary(path, matrix):
    np.asarray(matrix, dtype="<f8").ravel(order="F").tofile(path)


def load_expression(path, sample_ids):
    with open_text(path) as f:
        original_header = next(csv.reader(f, delimiter="\t"))
    if len(original_header) != len(set(original_header)):
        raise ValueError("Duplicate expression header identifiers")
    d = pd.read_csv(path, sep="\t", compression="infer", dtype={"phenotype_id": str})
    if d.shape[1] < 5:
        raise ValueError("Expression must be a BED table with 4 metadata columns and sample columns")
    header = list(d.columns[:4])
    if header[0].lstrip("#").lower() not in ("chr", "chrom", "chromosome") or header[1:3] != ["start", "end"]:
        raise ValueError(f"Unexpected BED header: {header}")
    missing = set(sample_ids) - set(d.columns[4:])
    if missing:
        raise ValueError(f"Liver IDs absent from expression: {sorted(missing)[:10]}")
    ids = d.iloc[:, 3].astype(str)
    if d.iloc[:, 3].isna().any() or ids.duplicated().any() or (ids.str.len() == 0).any():
        raise ValueError("Missing or duplicate phenotype IDs")
    starts = pd.to_numeric(d.iloc[:, 1], errors="raise").to_numpy(float)
    ends = pd.to_numeric(d.iloc[:, 2], errors="raise").to_numpy(float)
    if not np.all(np.isfinite(starts) & np.isfinite(ends) & (starts >= 0) &
                  (starts == np.floor(starts)) & (ends == starts + 1)):
        raise ValueError("Expected 0-based BED start and 1-based TSS=end=start+1")
    expr = d[sample_ids].apply(pd.to_numeric, errors="raise").to_numpy(float)
    genes = pd.DataFrame({"gene_id": ids, "chr": [chrom_number(x) for x in d.iloc[:, 0]], "center": ends.astype(int)})
    reasons = np.full(len(d), "", dtype=object)
    reasons[genes.chr.isna().to_numpy()] = "not_autosomal"
    reasons[~np.isfinite(expr).all(axis=1)] = "nonfinite_expression"
    finite = np.isfinite(expr).all(axis=1)
    reasons[finite & (np.nanvar(expr, axis=1) <= 1e-12)] = "zero_expression_variance"
    removed = genes.loc[reasons != ""].copy()
    removed["reason"] = reasons[reasons != ""]
    keep = reasons == ""
    return genes.loc[keep].reset_index(drop=True), expr[keep], removed


def load_covariates(path, sample_ids):
    d = pd.read_csv(path, sep="\t", index_col=0, keep_default_na=False)
    d.index = d.index.astype(str)
    d.columns = d.columns.astype(str)
    if d.index.duplicated().any() or d.columns.duplicated().any():
        raise ValueError("Duplicate covariate sample or variable identifiers")
    rows = set(sample_ids).issubset(d.index)
    cols = set(sample_ids).issubset(d.columns)
    if rows == cols:
        raise ValueError("Cannot unambiguously identify sample axis in covariates")
    d = d.loc[sample_ids] if rows else d[sample_ids].T
    values = d.apply(pd.to_numeric, errors="raise").to_numpy(float)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite covariates; no automatic sample dropping")
    X = np.ones((len(sample_ids), 1))
    kept, dropped = ["Intercept"], []
    for name, v in zip(d.columns, values.T):
        sd = np.std(v)
        if sd < 1e-12:
            dropped.append({"name": str(name), "reason": "constant_with_intercept"})
            continue
        v = (v - np.mean(v)) / sd
        candidate = np.column_stack((X, v))
        if np.linalg.matrix_rank(candidate, tol=1e-9) < candidate.shape[1]:
            dropped.append({"name": str(name), "reason": "linearly_dependent"})
        else:
            X = candidate
            kept.append(str(name))
    if len(sample_ids) - X.shape[1] - 1 <= 0:
        raise ValueError("No residual degrees of freedom")
    return X, kept, dropped


def decode_dosages(fields, format_keys, sample_columns):
    # DS is preferred when present; a missing DS remains missing, not a hidden GT substitution.
    if "DS" in format_keys:
        index, kind = format_keys.index("DS"), "DS"
    elif "GT" in format_keys:
        index, kind = format_keys.index("GT"), "GT"
    else:
        raise ValueError("VCF contains neither FORMAT/DS nor FORMAT/GT")
    out = np.full(len(sample_columns), np.nan)
    for k, col in enumerate(sample_columns):
        tokens = fields[col].split(":")
        if index >= len(tokens) or tokens[index] in (".", "", "./.", ".|."):
            continue
        token = tokens[index]
        if kind == "DS":
            value = float(token)
            if not np.isfinite(value) or not 0 <= value <= 2:
                raise ValueError(f"Invalid biallelic diploid dosage: {token}")
            out[k] = value
        else:
            alleles = token.replace("|", "/").split("/")
            if len(alleles) != 2:
                raise ValueError(f"Non-diploid autosomal genotype: {token}")
            if "." in alleles:
                continue
            if any(x not in ("0", "1") for x in alleles):
                raise ValueError(f"Non-biallelic genotype: {token}")
            out[k] = int(alleles[0]) + int(alleles[1])
    return out, kind


class GRMAccumulator:
    def __init__(self, n, spacing, window, r2, batch=512):
        self.spacing, self.window, self.r2, self.batch = spacing, window, r2, batch
        self.history = deque()
        self.last = -10**18
        self.pending = []
        self.count = 0
        self.cross = np.zeros((n, n))

    def add(self, pos, g, af):
        if pos - self.last < self.spacing:
            return False
        z = (g - 2 * af) / np.sqrt(2 * af * (1 - af))
        norm = np.linalg.norm(z)
        if norm <= 1e-12:
            return False
        unit = z / norm
        while self.history and pos - self.history[0][0] > self.window:
            self.history.popleft()
        if any(float(unit @ previous)**2 > self.r2 for _, previous in self.history):
            return False
        self.history.append((pos, unit))
        self.last = pos
        self.pending.append(z)
        self.count += 1
        if len(self.pending) >= self.batch:
            self.flush()
        return True

    def flush(self):
        if self.pending:
            z = np.asarray(self.pending)
            self.cross += z.T @ z
            self.pending = []


def prepare(raw, out, expected_samples=411, maf=0.05, missing=0.05, window=1_000_000,
            grm_spacing=50_000, grm_window=500_000, grm_r2=0.2, min_grm=1000):
    raw, out = Path(raw).resolve(), Path(out).resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"Prepared directory is nonempty: {out}. Do not mix runs; use a new directory.")
    out.mkdir(parents=True, exist_ok=True)
    sample_ids = (raw / "rat_ids.txt").read_text().split()
    if len(sample_ids) != len(set(sample_ids)) or len(sample_ids) != expected_samples:
        raise ValueError(f"Expected {expected_samples} distinct Liver IDs, found {len(sample_ids)}")
    genes, expression, excluded = load_expression(raw / "expression.bed.gz", sample_ids)
    X, x_names, dropped = load_covariates(raw / "covariates.tsv", sample_ids)
    excluded.to_csv(out / "excluded_genes_expression.csv", index=False)
    pd.DataFrame(dropped, columns=["name", "reason"]).to_csv(out / "dropped_redundant_covariates.csv", index=False)
    pd.DataFrame({"sample_id": sample_ids}).to_csv(out / "samples.tsv", sep="\t", index=False)
    pd.DataFrame(X, index=sample_ids, columns=x_names).to_csv(out / "fixed_effect_design.tsv", sep="\t", index_label="sample_id")
    accum = {c: GRMAccumulator(len(sample_ids), grm_spacing, grm_window, grm_r2) for c in AUTOSOMES}
    gene_rows = {c: np.flatnonzero(genes.chr.to_numpy() == c) for c in AUTOSOMES}
    intervals = {}
    for c in AUTOSOMES:
        merged = []
        for tss in sorted(genes.iloc[gene_rows[c]].center.to_numpy()):
            lo, hi = max(1, int(tss) - window), int(tss) + window
            if merged and lo <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], hi)
            else:
                merged.append([lo, hi])
        intervals[c] = merged
    interval_index = Counter()
    positions = {c: [] for c in AUTOSOMES}
    handles, writers = {}, {}
    counts, format_counts = Counter(), Counter()
    for c in AUTOSOMES:
        d = out / f"RatGTEx_Liver_chr{c}"
        d.mkdir()
        handles[c] = ((d / "G.bin").open("wb"), (d / "markers.tsv").open("w", newline=""))
        writers[c] = csv.writer(handles[c][1], delimiter="\t", lineterminator="\n")
        writers[c].writerow(["snp_id", "chr", "pos", "ref", "alt"])
    previous_chr, previous_pos = None, -1
    seen_chr = set()
    sample_columns = None
    keys_at_position = set()
    key_position = None
    vcf = raw / "genotypes.vcf.gz"
    if not vcf.exists():
        vcf = raw / "genotypes.vcf"  # Offline synthetic fixtures only.
    try:
        with open_text(vcf) as f:
            for line in f:
                if line.startswith("##"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if line.startswith("#CHROM"):
                    names = fields[9:]
                    if len(set(names)) != len(names) or not set(sample_ids).issubset(names):
                        raise ValueError("VCF IDs are duplicate or do not include every Liver ID")
                    mapping = {name: i + 9 for i, name in enumerate(names)}
                    sample_columns = [mapping[name] for name in sample_ids]
                    continue
                if sample_columns is None:
                    raise ValueError("VCF #CHROM header missing")
                counts["records_read"] += 1
                if counts["records_read"] % 100_000 == 0:
                    print(f"{time.ctime()} records={counts['records_read']:,} contig={fields[0]} pos={fields[1]}", flush=True)
                c = chrom_number(fields[0])
                if c is None:
                    counts["non_autosomal"] += 1
                    continue
                pos = int(fields[1])
                if c != previous_chr:
                    if c in seen_chr:
                        raise ValueError("VCF chromosomes are interleaved")
                    seen_chr.add(c)
                    previous_chr, previous_pos = c, -1
                if pos < 1 or pos < previous_pos:
                    raise ValueError("VCF positions must be positive and sorted per chromosome")
                previous_pos = pos
                ref, alt = fields[3:5]
                if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                    counts["not_biallelic_snp"] += 1
                    continue
                if fields[6] not in ("PASS", "."):
                    counts["failed_vcf_filter"] += 1
                    continue
                variant_key = (c, pos, ref, alt)
                if (c, pos) != key_position:
                    keys_at_position = set()
                    key_position = (c, pos)
                if variant_key in keys_at_position:
                    raise ValueError(f"Duplicate VCF variant: {variant_key}")
                keys_at_position.add(variant_key)
                dosage, kind = decode_dosages(fields, fields[8].split(":"), sample_columns)
                format_counts[kind] += 1
                observed = np.isfinite(dosage)
                if 1 - observed.mean() > missing or not observed.any():
                    counts["missingness"] += 1
                    continue
                af = float(dosage[observed].mean() / 2)
                if min(af, 1 - af) < maf:
                    counts["low_maf"] += 1
                    continue
                dosage[~observed] = 2 * af
                if np.var(dosage) <= 1e-12:
                    counts["monomorphic"] += 1
                    continue
                counts[f"qc_chr{c}"] += 1
                accum[c].add(pos, dosage, af)
                k = interval_index[c]
                while k < len(intervals[c]) and pos > intervals[c][k][1]:
                    k += 1
                interval_index[c] = k
                if k < len(intervals[c]) and intervals[c][k][0] <= pos <= intervals[c][k][1]:
                    np.asarray(dosage, dtype="<f8").tofile(handles[c][0])
                    writers[c].writerow([f"chr{c}:{pos}:{ref}:{alt}", c, pos, ref, alt])
                    positions[c].append(pos)
    finally:
        for binary, markers in handles.values():
            binary.close()
            markers.close()
    if sample_columns is None or seen_chr != set(AUTOSOMES):
        raise ValueError(f"Expected all 20 autosomes, saw {sorted(seen_chr)}; check contig naming and assembly")
    for a in accum.values():
        a.flush()
    total_cross = sum((a.cross for a in accum.values()), np.zeros((len(sample_ids), len(sample_ids))))
    total_markers = sum(a.count for a in accum.values())
    summaries, no_cis = [], []
    for c in AUTOSOMES:
        d = out / f"RatGTEx_Liver_chr{c}"
        indices = gene_rows[c]
        pos = np.asarray(positions[c], dtype=np.int64)
        kept, cis = [], []
        for j in indices:
            tss = int(genes.iloc[j].center)
            lo = int(np.searchsorted(pos, tss - window, side="left"))
            hi = int(np.searchsorted(pos, tss + window, side="right"))
            if hi <= lo:
                no_cis.append({"gene_id": genes.iloc[j].gene_id, "chr": c, "reason": "no_qc_cis_snps"})
            else:
                kept.append(j)
                cis.append(list(range(int(lo), hi)))
        if not kept or not len(pos):
            raise ValueError(f"No tested genes or SNPs on chr{c}; abort full-autosome run")
        n_grm = total_markers - accum[c].count
        if n_grm < min_grm:
            raise ValueError(f"LOCO chr{c}: only {n_grm} GRM markers; minimum {min_grm}")
        K = (total_cross - accum[c].cross) / n_grm
        K = (K + K.T) / 2
        K /= np.trace(K) / len(sample_ids)
        if not np.isfinite(K).all() or np.linalg.eigvalsh(K).min() < -1e-7:
            raise ValueError(f"Invalid LOCO kinship chr{c}")
        g = genes.iloc[kept].copy()
        g["chr"] = c
        g.to_csv(d / "genes.tsv", sep="\t", index=False)
        pd.DataFrame({"sample_id": sample_ids}).to_csv(d / "samples.tsv", sep="\t", index=False)
        write_binary(d / "X.bin", X)
        write_binary(d / "Y.bin", expression[kept].T)
        write_binary(d / "K.bin", K)
        notes = {"dataset": "RatGTEx v4 Liver", "assembly": "GRCr8/rn8", "expression": "official normalized BED; no second normalization",
                 "grm": "LOCO, standardized ALT dosage, greedy LD-thinned markers, mean diagonal normalized to 1",
                 "grm_markers_excluding_chr": n_grm, "grm_markers_this_chr": accum[c].count,
                 "grm_ld_r2": grm_r2, "grm_ld_window_bp": grm_window, "grm_min_spacing_bp": grm_spacing,
                 "dosage": "DS preferred if present; otherwise diploid GT; missing mean-imputed after sample-subset QC",
                 "permutation_caveat": "Original genotype row permutation fixes X/K; exchangeability not established"}
        write_json(d / "manifest.json", {"schema": "lmm-real-v1", "scenario": "kinship", "dtype": "float64",
                   "endian": "little", "order": "F", "dims": {"X": list(X.shape), "Y": [len(sample_ids), len(kept)],
                   "G": [len(sample_ids), len(pos)], "K": list(K.shape)}, "cis_window_bp": window,
                   "x_names": x_names, "cis": cis, "notes": notes})
        (d / "CONVERSION_COMPLETE").write_text("Prepared for unmodified user core\n")
        summaries.append({"chromosome": c, "samples": len(sample_ids), "genes": len(kept), "stored_cis_snps": len(pos),
                          "cis_pairs": sum(map(len, cis)), "LOCO_grm_markers": n_grm, "covariates_including_intercept": X.shape[1]})
    pd.DataFrame(no_cis, columns=["gene_id", "chr", "reason"]).to_csv(out / "excluded_genes_no_cis.csv", index=False)
    pd.DataFrame(summaries).to_csv(out / "preparation_summary.csv", index=False)
    raw_manifest = raw / "download_manifest.json"
    write_json(out / "preparation_config.json", {"release": "v4", "assembly": "GRCr8/rn8", "expected_samples": expected_samples,
               "maf": maf, "max_missing": missing, "cis_window_bp": window, "grm_min_spacing_bp": grm_spacing,
               "grm_ld_window_bp": grm_window, "grm_ld_r2": grm_r2, "min_grm_markers": min_grm,
               "sample_ids": sample_ids, "covariates": x_names, "variant_qc_counts": dict(counts),
               "format_counts": dict(format_counts), "download_manifest": json.loads(raw_manifest.read_text()) if raw_manifest.exists() else "synthetic_fixture",
               "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__})
    (out / "PREPARED_SUCCESS").write_text("All 20 autosomes ready; gene-level FDR must be pooled globally\n")
    print(pd.DataFrame(summaries).to_string(index=False), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--expected-samples", type=int, default=411)
    p.add_argument("--maf", type=float, default=0.05)
    p.add_argument("--missing", type=float, default=0.05)
    p.add_argument("--window", type=int, default=1_000_000)
    p.add_argument("--grm-spacing", type=int, default=50_000)
    p.add_argument("--grm-window", type=int, default=500_000)
    p.add_argument("--grm-r2", type=float, default=0.2)
    p.add_argument("--min-grm", type=int, default=1000)
    a = p.parse_args()
    if not (0 < a.maf < .5 and 0 <= a.missing < 1 and 0 < a.grm_r2 <= 1 and
            a.window > 0 and a.grm_spacing >= 0 and a.grm_window >= a.grm_spacing and a.min_grm > 0):
        p.error("Invalid QC, cis or GRM parameters")
    prepare(**vars(a))


if __name__ == "__main__":
    main()
