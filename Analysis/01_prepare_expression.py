"""Prepare the primary expression matrices and BayesPrism raw counts.

Run from any directory:
  python 01_prepare_expression.py --expression --toil inputs/TcgaTargetGtex_RSEM_Hugo_norm_count.gz --download
  python 01_prepare_expression.py --bulk --download

Put cached GDC files in inputs/gdc/<file_uuid>.tsv to avoid downloading again.
--toil accepts the complete Xena matrix or its exact primary-tumor subset.
TCGA values are already log2(normalized_count + 1); do not transform again.
CPTAC uses STAR tpm_unstranded. BayesPrism uses integer unstranded counts.
"""
from pathlib import Path
import argparse, hashlib, json, time
import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent

def digest(path):
    h = hashlib.md5()
    with path.open('rb') as f:
        for part in iter(lambda: f.read(8 * 1024 * 1024), b''): h.update(part)
    return h.hexdigest()

def get_file(row, cache, download):
    path = cache / (row.file_uuid + '.tsv')
    if path.exists() and digest(path) == row.md5: return path
    if not download:
        raise FileNotFoundError(f'Missing or MD5-mismatched file: {path}. Use --download.')
    cache.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.partial')
    for attempt in range(4):
        try:
            with requests.get(row.download_url, stream=True, timeout=(30, 300)) as response:
                response.raise_for_status()
                with temporary.open('wb') as f:
                    for part in response.iter_content(1024 * 1024): f.write(part)
            if digest(temporary) != row.md5: raise ValueError('GDC MD5 mismatch')
            temporary.replace(path)
            return path
        except (requests.RequestException, ValueError):
            if attempt == 3: raise
            time.sleep(2 ** attempt)

def read_star(path, value):
    d = pd.read_csv(path, sep='\t', comment='#', usecols=['gene_id', 'gene_name', value])
    d = d[d.gene_id.str.startswith('ENSG') & d.gene_name.notna()].copy()
    d['gene'] = d.gene_name.str.strip().str.upper()
    d = d[~d.gene.isin(['', 'NA'])]
    x = d[value].to_numpy()
    if not np.isfinite(x).all() or (x < 0).any(): raise ValueError(f'Invalid STAR values: {path}')
    if value == 'unstranded' and not np.equal(x, np.floor(x)).all(): raise ValueError('Noninteger counts')
    return d.groupby('gene', sort=True)[value].sum()

def prepare_expression(args, out):
    if args.toil is None: raise ValueError('--expression requires --toil')
    ref = pd.read_csv(HERE / 'manifests/reference_patients.csv')
    tcga = ref[ref.dataset.eq('TCGA')]
    header = pd.read_csv(args.toil, sep='\t', nrows=0).columns.tolist()
    columns = [header[0], *tcga.expression_column]
    chunks = []
    for chunk in pd.read_csv(args.toil, sep='\t', usecols=columns, chunksize=2000):
        chunk = chunk.set_index(header[0]).loc[:, tcga.expression_column]
        chunk.index = chunk.index.astype(str).str.strip().str.upper()
        chunks.append(chunk)
    matrix = pd.concat(chunks)
    if not matrix.index.is_unique: raise ValueError('Unexpected duplicate TCGA symbols; no duplicate rows were removed in the primary data')
    if not np.isfinite(matrix.to_numpy()).all(): raise ValueError('Nonfinite TCGA expression')
    matrix.columns = tcga.id
    matrix.to_csv(out / 'TCGA_log_expression.tsv.gz', sep='\t', index_label='gene')
    manifest = pd.read_csv(HERE / 'manifests/CPTAC_expression_files.csv')
    for co, block in manifest.groupby('cohort', sort=False):
        series = [read_star(get_file(row, args.cache, args.download), 'tpm_unstranded').rename(row.id) for row in block.itertuples()]
        matrix = pd.concat(series, axis=1)
        if matrix.isna().any().any(): raise ValueError('GDC gene annotation differs between files')
        np.log2(matrix + 1).to_csv(out / f'CPTAC_{co}_log_expression.tsv.gz', sep='\t', index_label='gene')
        print('Prepared CPTAC', co, matrix.shape, flush=True)

def prepare_counts(args, out):
    manifest = pd.read_csv(HERE / 'manifests/bulk_count_files.csv')
    for co, block in manifest.groupby('cohort', sort=False):
        genes = (HERE / f'manifests/{co}_modeled_genes.txt').read_text().splitlines()
        columns = []
        for row in block.itertuples():
            counts = read_star(get_file(row, args.cache, args.download), 'unstranded')
            if not set(genes).issubset(counts.index): raise ValueError(f'Missing modeled genes: {row.file_uuid}')
            columns.append(counts.loc[genes].astype('int64').rename(row.id))
        matrix = pd.concat(columns, axis=1)
        if (matrix.sum(axis=0) <= 0).any(): raise ValueError('Empty bulk sample')
        matrix.to_csv(out / f'{co}_counts.tsv.gz', sep='\t', index_label='gene')
        print('Prepared raw counts', co, matrix.shape, flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--expression', action='store_true')
    parser.add_argument('--bulk', action='store_true')
    parser.add_argument('--toil', type=Path)
    parser.add_argument('--cache', type=Path, default=HERE / 'inputs/gdc')
    parser.add_argument('--download', action='store_true')
    parser.add_argument('--output', type=Path, default=HERE / 'output/expression')
    args = parser.parse_args()
    if not (args.expression or args.bulk): parser.error('Choose --expression and/or --bulk')
    args.output.mkdir(parents=True, exist_ok=True)
    if args.expression: prepare_expression(args, args.output)
    if args.bulk: prepare_counts(args, args.output)
    (args.output / 'settings.json').write_text(json.dumps({'TCGA': 'Xena Toil log2 normalized count + 1', 'CPTAC': 'GDC log2 TPM + 1', 'BayesPrism': 'GDC integer unstranded counts', 'gene_model': 'GENCODE v36', 'frozen_file_selection': True}, indent=2))

if __name__ == '__main__': main()
