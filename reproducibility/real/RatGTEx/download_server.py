"""Download individual-level RatGTEx v4 inputs on the SERVER only."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

BASE = os.environ.get("RATGtex_DATA_BASE", "https://ratgtex.org/data/v4/")
if not BASE.endswith("/"):
    BASE += "/"
FILES = {
    "rat_ids.txt": "rat_ids/rat_ids.Liver.v4.txt",
    "covariates.tsv": "covar/covar.Liver.expression.v4.tsv",
    "expression.bed.gz": "phenos/phenos.Liver.expression.norm.v4_rn8.bed.gz",
    "gene_info.tsv": "gene.v4.tsv",
    "rat_info.tsv": "ref/RatGTEx_rats.v4.tsv",
    "sample_info.tsv": "ref/RatGTEx_samples.v4.tsv",
    "genotypes.vcf.gz": "geno/ratgtex_v4_round11_2.rn8.vcf.gz",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--plan", action="store_true", help="Print URLs without any downloads")
    ap.add_argument("--adopt-existing", action="store_true",
                    help="Hash files already present in --root and record them without downloading")
    a = ap.parse_args()
    root = Path(a.root).expanduser().resolve()
    if a.plan:
        print(json.dumps({"base": BASE, "files": FILES}, indent=2))
        return
    if not shutil.which("curl"):
        raise RuntimeError("curl is required on the server")
    root.mkdir(parents=True, exist_ok=True)
    manifest_path = root / "download_manifest.json"
    previous = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    free = shutil.disk_usage(root).free / 1024**3
    print(f"Available disk space: {free:.1f} GiB. The full-cohort VCF can be large.", flush=True)
    records = {}
    for name, relative in FILES.items():
        path = root / name
        url = BASE + relative
        record = previous.get("files", {}).get(name)
        if path.exists():
            digest = sha256(path)
            if record is None and a.adopt_existing:
                if path.stat().st_size == 0:
                    raise RuntimeError(f"Empty existing file: {path}")
                with open(path, "rb") as f:
                    first = f.read(512)
                if b"<html" in first.lower() or b"<!doctype" in first.lower():
                    raise RuntimeError(f"Existing file is an HTML page, not data: {path}")
                if name.endswith(".gz") and not first.startswith(b"\x1f\x8b"):
                    raise RuntimeError(f"Existing file is not gzip: {path}")
                record = {"url": url, "bytes": path.stat().st_size, "sha256": digest,
                          "downloaded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                          "provenance": "adopted_existing_file"}
                records[name] = record
                manifest_path.write_text(json.dumps({"release": "v4", "assembly": "GRCr8/rn8",
                                                     "files": records}, indent=2) + "\n")
                print(f"Adopted existing {name}", flush=True)
                continue
            if not record or record["url"] != url or record["sha256"] != digest:
                raise RuntimeError(f"Existing unverified or changed file: {path}; use a new raw directory")
            print(f"Verified existing {name}", flush=True)
            records[name] = record
            continue
        partial = root / (name + ".part")
        print(f"Downloading on server: {url}", flush=True)
        subprocess.run(["curl", "--fail", "--location", "--retry", "6", "--retry-delay", "10",
                        "--connect-timeout", "60", "--continue-at", "-", "--output", str(partial), url], check=True)
        if not partial.exists() or not partial.stat().st_size:
            raise RuntimeError(f"Empty download: {name}")
        with open(partial, "rb") as f:
            first = f.read(512)
        if b"<html" in first.lower() or b"<!doctype" in first.lower():
            raise RuntimeError(f"Received an HTML page instead of {name}")
        if name.endswith(".gz") and not first.startswith(b"\x1f\x8b"):
            raise RuntimeError(f"Not a gzip file: {name}")
        digest = sha256(partial)
        partial.rename(path)
        records[name] = {"url": url, "bytes": path.stat().st_size, "sha256": digest,
                         "downloaded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat()}
        manifest_path.write_text(json.dumps({"release": "v4", "assembly": "GRCr8/rn8", "files": records}, indent=2) + "\n")
    print("Server download complete. SHA256 checksums are local provenance, not publisher-supplied checksums.")


if __name__ == "__main__":
    main()
