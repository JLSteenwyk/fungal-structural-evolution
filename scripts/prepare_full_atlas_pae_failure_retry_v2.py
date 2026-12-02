#!/usr/bin/env python3
"""Prepare a retry queue from a readback-validated recovery reconciliation."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''): h.update(block)
    return h.hexdigest()


def key(model): return f"{model['model_id']}-v{model['version']}"


def rows(path, unfinalized=False):
    try:
        with gzip.open(path, 'rt', encoding='utf-8') as handle:
            for line in handle:
                if not line.endswith('\n'): raise ValueError('Partial disposition row')
                yield json.loads(line)
    except EOFError:
        if not unfinalized: raise


def status(row):
    model, result = row.get('model'), row.get('status')
    if not isinstance(model, dict) or result not in {'retrieval_verified', 'retrieval_failed'}: raise ValueError('Invalid disposition')
    needed = {'model', 'status', 'receipt_path', 'receipt_sha256', 'receipt'} if result == 'retrieval_verified' else {'model', 'status', 'error_type', 'error'}
    if set(row) != needed: raise ValueError('Invalid disposition schema')
    return model, result


def prepare(queue, preserved, recovery, readback_receipt, output, receipt, script):
    if output.exists() or receipt.exists(): raise FileExistsError('Fresh output and receipt required')
    audit = json.loads(readback_receipt.read_text())
    if audit.get('status') != 'passed_recovery_replacement_full_atlas_pae_readback': raise ValueError('Successful replacement-aware readback required')
    if digest(preserved) != audit['preserved_manifest_sha256'] or digest(recovery) != audit['recovery_manifest_sha256']:
        raise ValueError('Input manifest differs from independently read-back input')
    output.mkdir(parents=True); index = output/'source-index.sqlite3'; db = sqlite3.connect(index)
    try:
        db.execute('PRAGMA journal_mode=OFF'); db.execute('PRAGMA synchronous=OFF')
        db.execute('CREATE TABLE source (k TEXT PRIMARY KEY, ordinal INTEGER UNIQUE, raw TEXT NOT NULL, state TEXT NOT NULL, error_type TEXT)')
        expected = 0
        with queue.open() as handle:
            for ordinal, raw in enumerate(handle):
                model = json.loads(raw); db.execute('INSERT INTO source VALUES (?, ?, ?, ?, ?)', (key(model), ordinal, raw, 'missing', None)); expected += 1
                if expected % 10000 == 0: db.commit()
        db.commit(); old_counts = Counter(); recovery_counts = Counter(); final_errors = Counter(); replacements = 0
        for row in rows(preserved, unfinalized=True):
            model, result = status(row); found = db.execute('SELECT raw,state FROM source WHERE k=?', (key(model),)).fetchone()
            if found is None or json.loads(found[0]) != model or found[1] != 'missing': raise ValueError('Invalid or duplicate preserved disposition')
            db.execute('UPDATE source SET state=? WHERE k=?', ('preserved_verified' if result == 'retrieval_verified' else 'preserved_failed', key(model))); old_counts[result] += 1
        db.commit()
        for row in rows(recovery):
            model, result = status(row); found = db.execute('SELECT raw,state FROM source WHERE k=?', (key(model),)).fetchone()
            if found is None or json.loads(found[0]) != model: raise ValueError('Recovery disposition differs from source queue')
            if found[1] == 'preserved_verified': raise ValueError('Recovery replaces preserved verified disposition')
            if found[1] not in {'missing', 'preserved_failed'}: raise ValueError('Duplicate recovery disposition')
            if found[1] == 'preserved_failed': replacements += 1
            error = row['error_type'] if result == 'retrieval_failed' else None
            db.execute('UPDATE source SET state=?, error_type=? WHERE k=?', ('recovery_verified' if result == 'retrieval_verified' else 'recovery_failed', error, key(model)))
            recovery_counts[result] += 1
            if error: final_errors[error] += 1
        db.commit()
        state_counts = dict(db.execute('SELECT state, COUNT(*) FROM source GROUP BY state'))
        if state_counts.get('missing', 0): raise ValueError('Source models lack final disposition')
        if replacements != old_counts['retrieval_failed']: raise ValueError('Not every preserved failure has a recovery disposition')
        final = {'retrieval_verified': state_counts.get('preserved_verified', 0)+state_counts.get('recovery_verified', 0), 'retrieval_failed': state_counts.get('recovery_failed', 0)}
        if final != audit['final_dispositions'] or expected != audit['expected_models']:
            raise ValueError('Final source reconciliation differs from independent readback')
        retry = output/'retry_queue.jsonl'
        with retry.open('x') as handle:
            for raw, in db.execute("SELECT raw FROM source WHERE state='recovery_failed' ORDER BY ordinal"):
                handle.write(raw if raw.endswith('\n') else raw+'\n')
        result = dict(status='prepared_full_atlas_pae_replacement_aware_failure_retry_queue', checked_utc=datetime.now(timezone.utc).isoformat(), expected_models=expected,
                      preserved_dispositions=dict(old_counts), recovery_dispositions=dict(recovery_counts), final_dispositions=final,
                      replaced_preserved_failures=replacements, error_types=dict(final_errors), retry_models=final['retrieval_failed'],
                      source_queue=str(queue), source_queue_sha256=digest(queue), preserved_manifest_sha256=digest(preserved), recovery_manifest_sha256=digest(recovery),
                      readback_receipt=str(readback_receipt), readback_receipt_sha256=digest(readback_receipt), retry_queue=str(retry), retry_queue_sha256=digest(retry), script_sha256=digest(script),
                      scope='Read-only source-key reconciliation after independently validated recovery readback. Recovery rows replace retained failures; retry queue contains only final explicit retrieval failures.')
        with receipt.open('x') as handle: json.dump(result, handle, indent=2); handle.write('\n')
        return result
    finally: db.close()


def self_test(script):
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp); queue=root/'queue'; old=root/'old.gz'; recovery=root/'recovery.gz'; readback=root/'audit'
        models=[dict(model_id=f'M{i}', version=6) for i in range(3)]; queue.write_text(''.join(json.dumps(x)+'\n' for x in models))
        with gzip.open(old, 'wt') as h:
            h.write(json.dumps(dict(model=models[0], status='retrieval_verified', receipt_path='a', receipt_sha256='a', receipt={}))+'\n')
            h.write(json.dumps(dict(model=models[1], status='retrieval_failed', error_type='HTTPError', error='429'))+'\n')
        with gzip.open(recovery, 'wt') as h:
            h.write(json.dumps(dict(model=models[1], status='retrieval_verified', receipt_path='b', receipt_sha256='b', receipt={}))+'\n')
            h.write(json.dumps(dict(model=models[2], status='retrieval_failed', error_type='HTTPError', error='429'))+'\n')
        readback.write_text(json.dumps(dict(status='passed_recovery_replacement_full_atlas_pae_readback', preserved_manifest_sha256=digest(old), recovery_manifest_sha256=digest(recovery), expected_models=3, final_dispositions=dict(retrieval_verified=2, retrieval_failed=1))))
        result=prepare(queue, old, recovery, readback, root/'out', root/'receipt', script)
        assert result['retry_models']==1 and json.loads((root/'out/retry_queue.jsonl').read_text())['model_id']=='M2'
    return 'retry_only_final_recovery_failures'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--queue', type=Path); p.add_argument('--preserved-manifest', type=Path); p.add_argument('--recovery-manifest', type=Path); p.add_argument('--readback-receipt', type=Path); p.add_argument('--output', type=Path); p.add_argument('--receipt', type=Path); p.add_argument('--self-test', action='store_true')
    a=p.parse_args()
    if a.self_test: print(json.dumps(dict(status='passed_replacement_aware_failure_retry_queue_literal_control', check=self_test(Path(__file__))), indent=2)); return
    if not all((a.queue,a.preserved_manifest,a.recovery_manifest,a.readback_receipt,a.output,a.receipt)): p.error('queue, manifests, readback receipt, output and receipt are required')
    print(json.dumps(prepare(a.queue,a.preserved_manifest,a.recovery_manifest,a.readback_receipt,a.output,a.receipt,Path(__file__)), indent=2))


if __name__=='__main__': main()
