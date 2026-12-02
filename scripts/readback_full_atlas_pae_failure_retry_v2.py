#!/usr/bin/env python3
"""Independently close a retry derived from replacement-aware PAE recovery."""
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
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()


def key(model): return f"{model['model_id']}-v{model['version']}"


def rows(path, unfinalized=False):
    try:
        with gzip.open(path,'rt',encoding='utf-8') as f:
            for line in f:
                if not line.endswith('\n'): raise ValueError('Partial disposition row')
                yield json.loads(line)
    except EOFError:
        if not unfinalized: raise


def check(row):
    model,status=row.get('model'),row.get('status')
    if not isinstance(model,dict) or status not in {'retrieval_verified','retrieval_failed'}: raise ValueError('Invalid disposition')
    fields={'model','status','receipt_path','receipt_sha256','receipt'} if status=='retrieval_verified' else {'model','status','error_type','error'}
    if set(row)!=fields: raise ValueError('Invalid disposition schema')
    return model,status


def audit(queue,preserved,recovery,recovery_readback,retry_manifest,retry_receipt,output,receipt,script):
    if output.exists() or receipt.exists(): raise FileExistsError('Fresh output and receipt required')
    base=json.loads(recovery_readback.read_text()); retry=json.loads(retry_receipt.read_text())
    if base.get('status')!='passed_recovery_replacement_full_atlas_pae_readback': raise ValueError('Replacement-aware recovery readback required')
    if retry.get('status')!='completed_full_atlas_pae_replacement_aware_failure_retry_pending_independent_readback': raise ValueError('Replacement-aware retry producer receipt required')
    if digest(preserved)!=base['preserved_manifest_sha256'] or digest(recovery)!=base['recovery_manifest_sha256'] or digest(retry_manifest)!=retry['retry_manifest_sha256']:
        raise ValueError('Input differs from bound upstream receipt')
    output.mkdir(parents=True); db=sqlite3.connect(output/'source-index.sqlite3')
    try:
        db.execute('PRAGMA journal_mode=OFF');db.execute('PRAGMA synchronous=OFF')
        db.execute('CREATE TABLE source(k TEXT PRIMARY KEY, model TEXT NOT NULL, state TEXT NOT NULL)')
        total=0
        with queue.open() as f:
            for raw in f:
                model=json.loads(raw);db.execute('INSERT INTO source VALUES(?,?,?)',(key(model),json.dumps(model,separators=(',',':')),'missing'));total+=1
                if total%10000==0: db.commit()
        db.commit(); replaced=0
        for row in rows(preserved,unfinalized=True):
            model,status=check(row); found=db.execute('SELECT model,state FROM source WHERE k=?',(key(model),)).fetchone()
            if found is None or json.loads(found[0])!=model or found[1]!='missing': raise ValueError('Invalid preserved disposition')
            db.execute('UPDATE source SET state=? WHERE k=?',('preserved_verified' if status=='retrieval_verified' else 'preserved_failed',key(model)))
        db.commit()
        for row in rows(recovery):
            model,status=check(row); found=db.execute('SELECT model,state FROM source WHERE k=?',(key(model),)).fetchone()
            if found is None or json.loads(found[0])!=model: raise ValueError('Recovery differs from source queue')
            if found[1]=='preserved_verified': raise ValueError('Recovery replaces preserved verification')
            if found[1] not in {'missing','preserved_failed'}: raise ValueError('Duplicate recovery disposition')
            if found[1]=='preserved_failed': replaced+=1
            db.execute('UPDATE source SET state=? WHERE k=?',('recovery_verified' if status=='retrieval_verified' else 'recovery_failed',key(model)))
        db.commit(); states=dict(db.execute('SELECT state,COUNT(*) FROM source GROUP BY state'))
        if states.get('missing',0): raise ValueError('Base manifests omit source models')
        final_failed=states.get('recovery_failed',0)
        if final_failed!=base['final_dispositions']['retrieval_failed'] or total!=base['expected_models']:
            raise ValueError('Reconstructed failure set differs from recovery readback')
        retried=set(); outcomes=Counter(); errors=Counter()
        for row in rows(retry_manifest):
            model,status=check(row); found=db.execute('SELECT model,state FROM source WHERE k=?',(key(model),)).fetchone()
            if found is None or json.loads(found[0])!=model or found[1]!='recovery_failed' or key(model) in retried:
                raise ValueError('Retry row is not a unique final recovery failure')
            retried.add(key(model)); outcomes['verified' if status=='retrieval_verified' else 'failed']+=1
            if status=='retrieval_failed': errors[row['error_type']]+=1
        expected_keys={row[0] for row in db.execute("SELECT k FROM source WHERE state='recovery_failed'")}
        if retried!=expected_keys: raise ValueError('Retry dispositions are not exactly the final failure set')
        if outcomes['verified']!=retry['counts']['verified'] or outcomes['failed']!=retry['counts']['failed'] or len(retried)!=retry['expected_models']:
            raise ValueError('Retry census differs from producer receipt')
        result=dict(status='passed_replacement_aware_full_atlas_pae_retry_closure',checked_utc=datetime.now(timezone.utc).isoformat(),expected_models=total,
                    final_base_failures=final_failed,replaced_preserved_failures=replaced,retry_dispositions=dict(outcomes),retry_error_types=dict(errors),final_explicit_failures=outcomes['failed'],
                    source_queue_sha256=digest(queue),preserved_manifest_sha256=digest(preserved),recovery_manifest_sha256=digest(recovery),recovery_readback_sha256=digest(recovery_readback),retry_manifest_sha256=digest(retry_manifest),retry_receipt_sha256=digest(retry_receipt),independent_reader_sha256=digest(script),scientific_eligibility=False,gpu=False,new_predictions=0,
                    scope='Independent closure of a retry queue proven to equal exactly the final explicit failure set after replacement-aware recovery reconciliation. It retains any post-retry failures explicitly and does not establish biological inference.')
        receipt.write_text(json.dumps(result,indent=2)+'\n');(output/'state.json').write_text(json.dumps(dict(stage='complete',retry_dispositions=dict(outcomes)),indent=2)+'\n');return result
    finally: db.close()


def self_test(script):
    with tempfile.TemporaryDirectory() as t:
        root=Path(t); model=dict(model_id='M1',version=6);queue=root/'q';queue.write_text(json.dumps(model)+'\n');old=root/'old.gz';rec=root/'rec.gz';retry=root/'retry.gz'
        failure=dict(model=model,status='retrieval_failed',error_type='HTTPError',error='429')
        for path,records in ((old,[failure]),(rec,[failure]),(retry,[failure])):
            with gzip.open(path,'wt') as h:
                for r in records:h.write(json.dumps(r)+'\n')
        base=root/'base';base.write_text(json.dumps(dict(status='passed_recovery_replacement_full_atlas_pae_readback',preserved_manifest_sha256=digest(old),recovery_manifest_sha256=digest(rec),expected_models=1,final_dispositions=dict(retrieval_verified=0,retrieval_failed=1))))
        producer=root/'producer';producer.write_text(json.dumps(dict(status='completed_full_atlas_pae_replacement_aware_failure_retry_pending_independent_readback',retry_manifest_sha256=digest(retry),expected_models=1,counts=dict(verified=0,failed=1))))
        result=audit(queue,old,rec,base,retry,producer,root/'out',root/'receipt',script);assert result['final_explicit_failures']==1
    return 'replacement_aware_final_failure_set'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('queue','preserved-manifest','recovery-manifest','recovery-readback','retry-manifest','retry-receipt','output','receipt'):p.add_argument('--'+name,type=Path)
    p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:print(json.dumps(dict(status='passed_replacement_aware_retry_reader_literal_control',check=self_test(Path(__file__))),indent=2));return
    if not all((a.queue,a.preserved_manifest,a.recovery_manifest,a.recovery_readback,a.retry_manifest,a.retry_receipt,a.output,a.receipt)):p.error('all paths required')
    print(json.dumps(audit(a.queue,a.preserved_manifest,a.recovery_manifest,a.recovery_readback,a.retry_manifest,a.retry_receipt,a.output,a.receipt,Path(__file__)),indent=2))


if __name__=='__main__':main()
