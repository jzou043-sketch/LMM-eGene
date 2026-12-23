import json
import gzip
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace

import numpy as np

import run_fastqtl as f


def tsv(path, header, records):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in records),
                    encoding="ascii")


def fixture(root, prefix, scen, cells=False):
    rng = np.random.default_rng(12)
    m, snps, ng = 48, 20, 100
    subj = np.repeat(np.arange(m), 3) if cells else np.arange(m)
    n = len(subj)
    d = root / (prefix + "_chr1")
    d.mkdir()
    G = rng.binomial(2, .4, size=(m, snps)) + rng.uniform(0, .05, size=(m, snps))
    np.minimum(G, 2, out=G)
    X = np.column_stack((np.ones(n), rng.standard_normal(n)))
    Y = rng.standard_normal((n, ng))
    Y[:, :8] += (G[subj, 0] * 1.4)[:, None]
    for name, a in (("G", G), ("X", X), ("Y", Y)):
        np.asarray(a, dtype="<f8").ravel(order="F").tofile(d / f"{name}.bin")
    gene_ids = [f"g{i}" for i in range(ng)]
    tsv(d / "genes.tsv", ("gene_id", "chr", "center"), [(g, "1", 2000001 + i) for i, g in enumerate(gene_ids)])
    tsv(d / "markers.tsv", ("snp_id", "chr", "pos", "ref", "alt"),
        [(f"v{k}", "1", 1000100 + 1400 * k, "A", "C") for k in range(snps)])
    tsv(d / "samples.tsv", ("sample_id", "donor_id"), [(f"g{i}", f"d{j}") for i, j in enumerate(subj)])
    if cells:
        tsv(d / "donors.tsv", ("sampleid",), [(f"d{j}",) for j in range(m)])
    meta = dict(schema="lmm-real-v1", scenario=scen, dtype="float64", endian="little", order="F",
                cis_window_bp=1000000, x_names=["Intercept", "technical"],
                dims=dict(Y=[n, ng], X=[n, 2], G=[m, snps]), cis=[list(range(snps)) for _ in gene_ids],
                subject=subj.tolist(), counts=np.bincount(subj).tolist())
    (d / "manifest.json").write_text(json.dumps(meta), encoding="ascii")
    (d / "CONVERSION_COMPLETE").touch()
    ref = root / f"{prefix}.csv"
    f.write_rows(ref, [dict(gene_id=g, n_snps_tested=snps, qvalue_original=.04 if i < 8 else 1,
                            significant_original="TRUE" if i < 8 else "FALSE", lead_snp="v0",
                            lead_p=.01, elapsed_sec=.24) for i, g in enumerate(gene_ids)],
                 ("gene_id", "n_snps_tested", "qvalue_original", "significant_original",
                  "lead_snp", "lead_p", "elapsed_sec"))
    return ref, n, m, ng


if __name__ == "__main__":
    root = Path(os.environ.get("TEST_OUT", tempfile.gettempdir()))
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        tmp = Path(tmp)
        for prefix, scenario, modes in (("ONEK", "subject_ri", ("onek_cell", "onek_pseudobulk")),
            ("RAT", "kinship", ("ratgtex",)), ("GEU", "lowrank", ("geuvadis",))):
            ref, n, m, ng = fixture(tmp, prefix, scenario, scenario == "subject_ri")
            for mode in modes:
                f.MODES[mode] = (prefix, 1, "unused", scenario, n, m)
                out = tmp / mode
                f.plan(SimpleNamespace(mode=mode, input=tmp, out=out, reference=ref, snps_per_tile=30,
                                       save_nominal=mode != "ratgtex"))
                cfg = json.loads((out / "plan.json").read_text(encoding="utf-8"))
                for i in range(1, len(cfg["jobs"]) + 1):
                    f.run_task(SimpleNamespace(out=out, task=i))
                results = [r for x in out.glob("task*.csv") for r in f.rows(x, ",")]
                assert len(results) == ng and all(r["status"] == "ok" and r["n_cis"] == "20" for r in results)
                assert {int(r["n_samples"]) for r in results} == {m if mode == "onek_pseudobulk" else n}
                times = [r for x in out.glob("time*.csv") for r in f.rows(x, ",")]
                assert len(times) == len(cfg["jobs"]) and sum(int(r["n_cis_tested"]) for r in times) == ng * 20
                nominal_lines = 0
                for file in out.glob("nominal*.tsv.gz"):
                    with gzip.open(file, "rt") as stream:
                        assert stream.readline().strip().split("\t") == list(f.NOMINAL_COLS)
                        nominal_lines += sum(1 for _ in stream)
                assert nominal_lines == (ng * 20 if cfg["save_nominal"] else 0)
                if os.environ.get("RSCRIPT"):
                    import subprocess
                    subprocess.run([os.environ["RSCRIPT"], "--vanilla", str(Path(__file__).with_name("finalize.R")), str(out)], check=True)
                    comparison = f.rows(out / "fastqtl_gene_results.csv", ",")
                    assert len(comparison) == ng and all(float(r["lmm_reported_gene_elapsed_seconds"]) == .24 for r in comparison)
                    assert float(f.rows(out / "timing_summary.csv", ",")[0]["global_qvalue_seconds"]) >= 0
                print(mode, "PASS")
