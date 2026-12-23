"""Offline synthetic tests only. No network calls or real-data downloads."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

import prepare_ratgtex as prep


def fixture(root):
    raw = Path(root) / "raw"
    raw.mkdir(parents=True)
    rng = np.random.default_rng(23)
    ids = [f"synthetic_{i:02d}" for i in range(24)]
    (raw / "rat_ids.txt").write_text("\n".join(ids) + "\n")
    expression = rng.normal(size=(20, 24))
    # Deliberately reverse the expression sample axis and rotate the VCF sample axis.
    with gzip.open(raw / "expression.bed.gz", "wt", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["#chr", "start", "end", "phenotype_id"] + ids[::-1])
        for c in range(1, 21):
            writer.writerow([f"chr{c}", 99999, 100000, f"Gene_{c}"] + expression[c - 1, ::-1].tolist())
        writer.writerow(["chr1", 99999, 100000, "ConstantGene"] + [1.0] * 24)
    cov = pd.DataFrame({"PC1": rng.normal(size=24), "RNA1": rng.normal(size=24), "sex_constant": np.ones(24)}, index=ids)
    cov["PC1_duplicate"] = cov.PC1 * 2
    cov.T.to_csv(raw / "covariates.tsv", sep="\t", index_label="id")
    vcf_order = ids[7:] + ids[:7]
    first_dosage = None
    with gzip.open(raw / "genotypes.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(vcf_order) + "\n")
        for c in range(1, 21):
            for k, pos in enumerate((99950, 100000, 100050, 200000)):
                g = rng.binomial(2, .35, 24).astype(float)
                tokens = {}
                for i, sid in enumerate(ids):
                    gt = ("0/0", "0|1", "1/1")[int(g[i])]
                    tokens[sid] = f"{gt}:{g[i]}" if k == 0 else gt
                if k == 0:
                    tokens[ids[0]] = "0/0:."
                    g[0] = g[1:].mean()
                    if c == 1:
                        first_dosage = g.copy()
                fmt = "GT:DS" if k == 0 else "GT"
                f.write(f"chr{c}\t{pos}\t.\tA\tG\t.\tPASS\t.\t{fmt}\t" + "\t".join(tokens[sid] for sid in vcf_order) + "\n")
    return raw, ids, expression, first_dosage


class PreparationTests(unittest.TestCase):
    def test_ds_preferred_and_missing(self):
        values, kind = prep.decode_dosages(["0/0:1.2", "1/1:.", "0|1:0.4"], ["GT", "DS"], [0, 1, 2])
        self.assertEqual(kind, "DS")
        np.testing.assert_allclose(values[[0, 2]], [1.2, .4])
        self.assertTrue(np.isnan(values[1]))

    def test_gt_and_invalid_dosage(self):
        v, kind = prep.decode_dosages(["0|1", "1/1", "1/."], ["GT"], [0, 1, 2])
        np.testing.assert_allclose(v[:2], [1, 2])
        self.assertTrue(np.isnan(v[2]))
        with self.assertRaises(ValueError):
            prep.decode_dosages(["2.5"], ["DS"], [0])

    def test_ld_pruning(self):
        a = prep.GRMAccumulator(4, 10, 100, .2, batch=2)
        g = np.array([0, 1, 1, 2.])
        self.assertTrue(a.add(10, g, .5))
        self.assertFalse(a.add(15, g, .5))
        self.assertFalse(a.add(30, g, .5))
        self.assertTrue(a.add(200, g, .5))
        a.flush()
        self.assertEqual(a.count, 2)
        self.assertGreaterEqual(np.linalg.eigvalsh(a.cross).min(), -1e-10)

    def test_full_conversion(self):
        with tempfile.TemporaryDirectory() as temp:
            raw, ids, expression, dosage = fixture(temp)
            out = Path(temp) / "prepared"
            prep.prepare(raw, out, expected_samples=24, window=50, grm_spacing=0, grm_r2=1.0, min_grm=1)
            self.assertTrue((out / "PREPARED_SUCCESS").exists())
            K = []
            for c in range(1, 21):
                d = out / f"RatGTEx_Liver_chr{c}"
                m = json.loads((d / "manifest.json").read_text())
                self.assertEqual(m["cis"], [[0, 1, 2]])  # Both exact +/- window boundaries retained.
                np.testing.assert_allclose(np.fromfile(d / "Y.bin", dtype="<f8"), expression[c - 1])
                k = np.fromfile(d / "K.bin", dtype="<f8").reshape((24, 24), order="F")
                self.assertAlmostEqual(np.trace(k) / 24, 1)
                self.assertGreaterEqual(np.linalg.eigvalsh(k).min(), -1e-8)
                K.append(k)
            self.assertFalse(np.allclose(K[0], K[1]))
            g = np.fromfile(out / "RatGTEx_Liver_chr1/G.bin", dtype="<f8").reshape((24, 3), order="F")
            np.testing.assert_allclose(g[:, 0], dosage)
            dropped = pd.read_csv(out / "dropped_redundant_covariates.csv")
            self.assertEqual(set(dropped.name), {"sex_constant", "PC1_duplicate"})
            X, names, _ = prep.load_covariates(raw / "covariates.tsv", ids)
            pd.read_csv(raw / "covariates.tsv", sep="\t", index_col=0).T.to_csv(raw / "cov_rows.tsv", sep="\t", index_label="id")
            X2, names2, _ = prep.load_covariates(raw / "cov_rows.tsv", ids)
            np.testing.assert_allclose(X, X2)
            self.assertEqual(names, names2)
            with self.assertRaises(ValueError):
                prep.prepare(raw, out, expected_samples=24)

    def test_sample_mismatch_stops(self):
        with tempfile.TemporaryDirectory() as temp:
            raw, ids, _, _ = fixture(temp)
            with self.assertRaises(ValueError):
                prep.load_expression(raw / "expression.bed.gz", ids + ["absent_id"])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--make-fixture")
    a, other = p.parse_known_args()
    if a.make_fixture:
        raw, _, _, _ = fixture(a.make_fixture)
        prep.prepare(raw, Path(a.make_fixture) / "prepared", expected_samples=24,
                     window=50, grm_spacing=0, grm_r2=1.0, min_grm=1)
    else:
        unittest.main(argv=[__file__] + other)
