#!/usr/bin/env python3
"""Retrieve only source models left ``missing`` by an interrupted PAE audit."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import sqlite3
import time

from retrieve_marker_pae import retrieve


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''): h.update(block)
    return h.hexdigest()


def key(model): return f"{model['model_id']}-v{model['version']}"


def targets(database):
    con = sqlite3.connect(f'file:{Path(database).resolve()}?mode=ro', uri=True)
    try:
        schema = con.execute("SELECT sql FROM sqlite_master WHERE type='table' AND name='source'").fetchone()
        if schema != ('CREATE TABLE source (k TEXT PRIMARY KEY, model TEXT NOT NULL, state TEXT NOT NULL)',):
            raise ValueError('Unexpected checkpoint schema')
        for k, raw in con.execute("SELECT k, model FROM source WHERE state='missing' ORDER BY rowid"):
            model = json.loads(raw)
            if key(model) != k: raise ValueError('Checkpoint model key differs from record')
            yield model
    finally: con.close()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--checkpoint', type=Path, required=True); p.add_argument('--cache', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--receipt', type=Path, required=True)
    p.add_argument('--http-workers', type=int, default=2); p.add_argument('--window', type=int, default=64)
    p.add_argument('--minimum-free-gib', type=int, default=1024)
    a = p.parse_args()
    a.cache = a.cache.resolve()
    if a.output.exists() or a.receipt.exists(): raise FileExistsError('Fresh output and receipt paths required')
    if a.http_workers < 1 or a.window < a.http_workers: raise ValueError('Invalid HTTP concurrency/window')
    if shutil.disk_usage(a.cache).free < a.minimum_free_gib * 2**30: raise RuntimeError('Insufficient disk reserve')
    a.output.mkdir(parents=True); queue = a.output / 'missing_models.jsonl'
    count = 0
    with queue.open('x') as out:
        for model in targets(a.checkpoint): out.write(json.dumps(model, separators=(',', ':')) + '\n'); count += 1
    if not count: raise ValueError('Checkpoint has no missing models')
    counts, errors = Counter(), Counter(); started = time.monotonic(); manifest = a.output / 'dispositions.jsonl.gz'
    def state(stage):
        (a.output / 'state.json').write_text(json.dumps(dict(stage=stage, expected_models=count, counts=dict(counts), error_types=dict(errors), elapsed_seconds=time.monotonic()-started, http_workers=a.http_workers, window=a.window), indent=2)+'\n')
    def fetch(model):
        if shutil.disk_usage(a.cache).free < a.minimum_free_gib * 2**30: raise RuntimeError('Disk reserve reached')
        directory = a.cache / model['sequence_sha256'][:2]; directory.mkdir(exist_ok=True)
        existing = directory / f'{key(model)}.receipt.json'
        if existing.exists():
            result = json.loads(existing.read_text())
            if result.get('status') != 'verified' or any(result.get(x) != model[x] for x in ('model_id','version','sequence_sha256','length')):
                raise ValueError('Existing receipt identity mismatch')
            return result
        return retrieve(model, directory)
    state('retrieving_checkpoint_missing_models')
    with manifest.open('xb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz, io.TextIOWrapper(gz, encoding='utf-8', newline='') as out, ThreadPoolExecutor(max_workers=a.http_workers) as pool:
        source = iter(json.loads(line) for line in queue.open())
        pending, exhausted = {}, False
        while pending or not exhausted:
            while not exhausted and len(pending) < a.window:
                try: model = next(source)
                except StopIteration: exhausted = True; break
                pending[pool.submit(fetch, model)] = model
            if not pending: continue
            ready, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in ready:
                model = pending.pop(future); counts['attempted'] += 1
                try: result = future.result()
                except Exception as e:
                    errors[type(e).__name__] += 1; counts['failed'] += 1
                    row = dict(model=model, status='retrieval_failed', error_type=type(e).__name__, error=str(e))
                else:
                    if result.get('status') != 'verified' or any(result.get(x) != model[x] for x in ('model_id','version','sequence_sha256','length')): raise ValueError('Retriever identity mismatch')
                    rp = Path(result['path']).with_name(f'{key(model)}.receipt.json')
                    row = dict(model=model, status='retrieval_verified', receipt_path=str(rp), receipt_sha256=sha(rp), receipt=result)
                    counts['verified'] += 1; counts['compressed_bytes'] += result['compressed_bytes']; counts['json_bytes'] += result['json_bytes']
                out.write(json.dumps(row, separators=(',', ':'), allow_nan=False)+'\n')
                if counts['attempted'] % 100 == 0: out.flush(); state('retrieving_checkpoint_missing_models')
    if counts['attempted'] != count: raise ValueError('Target census differs from completed requests')
    result = dict(status='completed_checkpoint_missing_pae_recovery_pending_readback', checked_utc=datetime.now(timezone.utc).isoformat(), expected_models=count, counts=dict(counts), error_types=dict(errors), checkpoint=str(a.checkpoint), checkpoint_sha256=sha(a.checkpoint), target_queue_sha256=sha(queue), disposition_manifest_sha256=sha(manifest), source_hashes={str(Path(__file__)):sha(__file__), str(a.checkpoint):sha(a.checkpoint)}, scientific_eligibility=False, gpu=False, new_predictions=0, scope='Targeted HTTP retrieval only for models marked missing by the immutable source-key checkpoint. Existing matching receipts are retained without overwrite; absent targets are retrieved once.')
    with a.receipt.open('x') as out: json.dump(result, out, indent=2); out.write('\n')
    state('complete_pending_independent_readback'); print(json.dumps(result, indent=2))


if __name__ == '__main__': main()
