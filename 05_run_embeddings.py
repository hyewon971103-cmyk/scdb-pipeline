#!/usr/bin/env python
"""Validate project inputs and extract TF-Exemplar cell embeddings on CUDA."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import anndata as ad
import numpy as np
from scipy import sparse

BASE = None
CHECKPOINT = None


def write_json(path, value):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, indent=2, ensure_ascii=False))
    temp.replace(path)


def prepare(row):
    kap, species = row['KAP'], row['species']
    source = BASE / 'input' / kap / species / f'{kap}_{species}_MAD3_scDblFinder_raw_counts.h5ad'
    a = ad.read_h5ad(source)
    assert a.shape == (int(row['n_cells']), int(row['n_genes'])), source
    assert a.obs_names.is_unique, f'{kap}: duplicate cell IDs'
    genes = a.var['ensembl_id']
    assert genes.notna().all() and genes.is_unique, f'{kap}: invalid gene IDs'
    assert a.obs['assay'].notna().all(), f'{kap}: missing assay'
    vocab = json.loads((CHECKPOINT / 'vocabs' / 'assay_vocab.json').read_text())
    assert set(a.obs['assay'].astype(str)) <= set(vocab), f'{kap}: unknown assay'
    data = a.X.data if sparse.issparse(a.X) else np.asarray(a.X).ravel()
    for start in range(0, len(data), 1000000):
        chunk = data[start:start + 1000000]
        assert np.isfinite(chunk).all() and (chunk >= 0).all() and (chunk == np.floor(chunk)).all(), f'{kap}: invalid raw counts'
    assert (np.asarray(a.X.sum(axis=1)).ravel() > 0).all(), f'{kap}: empty cell'
    a.obs['tf_source_cell_id'] = a.obs_names.astype(str)
    target = BASE / 'prepared' / kap / species / source.name
    target.parent.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(target)
    del a
    print(f'INPUT_OK {kap} {species} cells={row["n_cells"]}', flush=True)
    return target


def validate_output(path, source, row):
    a = ad.read_h5ad(path)
    original = ad.read_h5ad(source, backed='r')
    try:
        ids = a.obs['tf_source_cell_id'].astype(str)
        assert a.n_obs == int(row['n_cells']) and ids.is_unique
        assert set(ids) == set(original.obs_names.astype(str)), 'Output cell IDs differ from input'
        matrix = np.asarray(a.obsm['embeddings'])
        assert matrix.shape == (a.n_obs, 2048), matrix.shape
        assert np.isfinite(matrix).all(), 'Non-finite embeddings'
        # Restore source row order and original cell IDs for downstream joins.
        a.obs_names = ids.to_numpy()
        a = a[original.obs_names].copy()
        a.obs.index.name = 'cell_id'
        a.uns['tf_model'] = 'tf-exemplar'
        a.uns['tf_checkpoint'] = str(CHECKPOINT)
        a.write_h5ad(path)
        np.save(path.parent / 'embeddings.npy', a.obsm['embeddings'])
        a.obs.to_csv(path.parent / 'cells.tsv', sep='\t')
        return list(matrix.shape)
    finally:
        original.file.close()


def main():
    global BASE, CHECKPOINT
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--preflight-only', action='store_true')
    args = parser.parse_args()
    BASE = args.root.resolve()
    CHECKPOINT = args.checkpoint.resolve()
    with (BASE / 'input' / 'selected_projects.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    # Species pilots first, then remaining projects by cell count.
    rows.sort(key=lambda r: (0 if r['KAP'] == 'KAP220207' else 1 if r['KAP'] == 'KAP241004' else 2, int(r['n_cells'])))
    for folder in ['prepared', 'output', 'logs']:
        (BASE / folder).mkdir(exist_ok=True)
    for required in ['model_weights.pt', 'config.json', 'vocabs/assay_vocab.json', *['vocabs/' + f for f in json.loads((CHECKPOINT / 'config.json').read_text())['model']['data_config']['esm2_mappings']]]:
        assert (CHECKPOINT / required).is_file(), required
    prepared = {(r['KAP'], r['species']): prepare(r) for r in rows}
    write_json(BASE / 'input_validation.json', {'status': 'PASS', 'projects': len(rows), 'cells': sum(int(r['n_cells']) for r in rows)})
    if args.preflight_only:
        return
    import torch
    if not torch.cuda.is_available():
        write_json(BASE / 'run_status.json', {'status': 'GPU_UNAVAILABLE', 'reason': 'torch.cuda.is_available() is False; GPU inference has not started', 'time': time.strftime('%Y-%m-%d %H:%M:%S')})
        raise SystemExit('GPU_UNAVAILABLE: CUDA device is not visible. Run this script on the GPU host with tf_env.')
    print(f'GPU: {torch.cuda.get_device_name(0)}', flush=True)
    cli = Path(sys.executable).parent / 'transcriptformer'
    failures = []
    for row in rows:
        kap, species = row['KAP'], row['species']
        outdir = BASE / 'output' / kap / species
        outdir.mkdir(parents=True, exist_ok=True)
        output = outdir / f'{kap}_{species}_embeddings.h5ad'
        marker = outdir / 'COMPLETE.json'
        if marker.exists() and output.exists():
            validate_output(output, prepared[(kap, species)], row)
            print(f'SKIP_VALIDATED {kap}', flush=True)
            continue
        start = time.time()
        success = False
        for batch in [8, 4, 2, 1]:
            log = BASE / 'logs' / f'{kap}_{species}_batch{batch}.log'
            cmd = [str(cli), 'inference', '--checkpoint-path', str(CHECKPOINT), '--data-file', str(prepared[(kap, species)]), '--output-path', str(outdir), '--output-filename', output.name, '--gene-col-name', 'ensembl_id', '--use-raw', 'false', '--emb-type', 'cell', '--batch-size', str(batch), '--num-gpus', '1', '--device', 'cuda', '--oom-dataloader', '--n-data-workers', '0']
            print(f'START {kap} batch={batch} log={log}', flush=True)
            with log.open('w') as stream:
                result = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, env={**os.environ, 'PYTHONUNBUFFERED': '1'})
            if result.returncode:
                message = log.read_text(errors='replace')
                if 'out of memory' in message.lower() and batch > 1:
                    continue
                failures.append(f'{kap}/{species}')
                write_json(outdir / 'FAILED.json', {'project': kap, 'stage': 'inference', 'exit_code': result.returncode, 'log': str(log)})
                break
            try:
                shape = validate_output(output, prepared[(kap, species)], row)
            except Exception as exc:
                failures.append(f'{kap}/{species}')
                write_json(outdir / 'FAILED.json', {'project': kap, 'stage': 'output_validation', 'error': repr(exc)})
                break
            elapsed = time.time() - start
            write_json(marker, {'project': kap, 'species': species, 'status': 'COMPLETE', 'shape': shape, 'batch_size': batch, 'seconds': elapsed, 'cells_per_second': int(row['n_cells']) / elapsed, 'output': str(output)})
            (outdir / 'FAILED.json').unlink(missing_ok=True)
            print(f'COMPLETE {kap} seconds={elapsed:.1f} shape={shape}', flush=True)
            success = True
            break
        if not success:
            print(f'FAILED {kap}', flush=True)
    with (BASE / 'run_summary.tsv').open('w') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['project', 'species', 'n_cells', 'status', 'seconds', 'output'])
        for row in rows:
            outdir = BASE / 'output' / row['KAP'] / row['species']
            marker = outdir / 'COMPLETE.json'
            info = json.loads(marker.read_text()) if marker.exists() else {}
            writer.writerow([row['KAP'], row['species'], row['n_cells'], info.get('status', 'FAILED'), info.get('seconds', ''), info.get('output', '')])
    write_json(BASE / 'run_status.json', {'status': 'FAILED' if failures else 'COMPLETE', 'failed_projects': failures})
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
