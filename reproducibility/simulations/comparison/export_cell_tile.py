"""Stream one coordinate-sorted FastQTL cell tile into BGZF files."""
import csv
import json
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np


@contextmanager
def bgzip_file(exe, path):
    with path.open('wb') as dest:
        with subprocess.Popen([exe, '-c'], stdin=subprocess.PIPE, stdout=dest) as proc:
            try:
                yield proc.stdin
            finally:
                proc.stdin.close()
            if proc.wait():
                raise RuntimeError(f'bgzip failed: {path}')


def export(plan_path, bgzip, tabix):
    p = json.loads(Path(plan_path).read_text(encoding='utf-8'))
    data, out = Path(p['data']), Path(p['out'])
    donor = np.asarray(p['subject'], dtype=np.int32) - 1
    assert donor.size == p['n_obs'] and donor.min() == 0 and donor.max() + 1 == p['n_donors']
    with (out / 'markers.tsv').open(newline='', encoding='utf-8') as f:
        markers = list(csv.DictReader(f, delimiter='\t'))
    with (out / 'genes.tsv').open(newline='', encoding='utf-8') as f:
        genes = list(csv.DictReader(f, delimiter='\t'))
    G = np.memmap(data / 'G.bin', dtype='<i4', mode='r', shape=(p['n_donors'], p['n_snps']), order='F')
    Y = np.memmap(data / f'Y_{p["mode"]}.bin', dtype='<f8', mode='r',
                  shape=(p['n_obs'], p['n_genes']), order='F')
    names = b'\t'.join(f'C{i+1}'.encode() for i in range(p['n_obs'])) + b'\n'
    gt_table = np.array([b'0/0\t', b'0/1\t', b'1/1\t'], dtype='S4')
    vcf = out / 'genotypes.vcf.gz'
    with bgzip_file(bgzip, vcf) as f:
        f.write(b'##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write(b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + names)
        for row in markers:
            g = G[donor, int(row['column']) - 1]
            if g.min() < 0 or g.max() > 2:
                raise ValueError('Invalid dosage in generated genotypes')
            head = '\t'.join((row['chr'], row['pos'], row['snp_id'], 'A','C','.','PASS','.','GT','')).encode()
            f.write(head + gt_table[g].tobytes()[:-1] + b'\n')
    bed = out / 'expression.bed.gz'
    with bgzip_file(bgzip, bed) as f:
        f.write(b'#chr\tstart\tend\tgene_id\t' + names)
        for row in genes:
            y = Y[:, int(row['column']) - 1]
            if not np.isfinite(y).all():
                raise ValueError('Nonfinite expression')
            head = f"{row['chr']}\t{int(row['tss'])-1}\t{row['tss']}\t{row['gene_id']}\t".encode()
            f.write(head + b'\t'.join(np.char.mod(b'%.12g', y).tolist()) + b'\n')
    for f, kind in [(vcf, 'vcf'), (bed, 'bed')]:
        subprocess.run([tabix, '-f', '-p', kind, str(f)], check=True)


if __name__ == '__main__':
    export(*sys.argv[1:])
