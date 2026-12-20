#!/usr/bin/env python3
"""Retry only explicit HTTP failures from a completed checkpoint PAE recovery."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil

from retrieve_marker_pae import retrieve


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def key(m): return f"{m['model_id']}-v{m['version']}"

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-receipt',type=Path,required=True);p.add_argument('--source-manifest',type=Path,required=True)
    p.add_argument('--cache',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--receipt',type=Path,required=True);p.add_argument('--http-workers',type=int,default=2)
    a=p.parse_args();a.cache=a.cache.resolve()
    if a.output.exists() or a.receipt.exists(): raise FileExistsError('Fresh output and receipt required')
    source=json.loads(a.source_receipt.read_text())
    if source.get('status')!='completed_checkpoint_missing_pae_recovery_pending_readback': raise ValueError('Completed source recovery receipt required')
    targets=[]
    with gzip.open(a.source_manifest,'rt') as f:
        for line in f:
            row=json.loads(line)
            if row.get('status')=='retrieval_failed':
                if row.get('error_type')!='HTTPError': raise ValueError('Only explicit HTTP failures may be retried')
                targets.append(row['model'])
    if len(targets)!=source['counts']['failed'] or len({key(m) for m in targets})!=len(targets): raise ValueError('Failure queue census differs from source receipt')
    a.output.mkdir(parents=True); queue=a.output/'retry_models.jsonl'
    with queue.open('x') as f:
        for m in targets: f.write(json.dumps(m,separators=(',',':'))+'\n')
    def fetch(m):
        d=a.cache/m['sequence_sha256'][:2];d.mkdir(exist_ok=True);rp=d/f'{key(m)}.receipt.json'
        if rp.exists(): raise RuntimeError('Retry target unexpectedly has a receipt')
        return retrieve(m,d)
    counts=Counter(); errors=Counter(); manifest=a.output/'retry_dispositions.jsonl.gz'
    with manifest.open('xb') as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0) as gz,io.TextIOWrapper(gz,encoding='utf-8',newline='') as out,ThreadPoolExecutor(max_workers=a.http_workers) as pool:
        jobs={pool.submit(fetch,m):m for m in targets}
        for future in as_completed(jobs):
            m=jobs[future];counts['attempted']+=1
            try: r=future.result()
            except Exception as e: errors[type(e).__name__]+=1;counts['failed']+=1;row=dict(model=m,status='retrieval_failed',error_type=type(e).__name__,error=str(e))
            else:
                if r.get('status')!='verified' or any(r.get(x)!=m[x] for x in ('model_id','version','sequence_sha256','length')): raise ValueError('Retriever identity mismatch')
                rp=Path(r['path']).with_name(f'{key(m)}.receipt.json');counts['verified']+=1;row=dict(model=m,status='retrieval_verified',receipt_path=str(rp),receipt_sha256=sha(rp),receipt=r)
            out.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
    if counts['attempted']!=len(targets): raise ValueError('Retry census differs')
    result=dict(status='completed_checkpoint_pae_http_retry_pending_independent_readback',checked_utc=datetime.now(timezone.utc).isoformat(),expected_models=len(targets),counts=dict(counts),error_types=dict(errors),source_receipt_sha256=sha(a.source_receipt),source_manifest_sha256=sha(a.source_manifest),retry_manifest_sha256=sha(manifest),source_hashes={str(Path(__file__)):sha(__file__)},scientific_eligibility=False,gpu=False,new_predictions=0,scope='One retry per explicit HTTP failure from checkpoint PAE recovery; existing verified cache records cannot be overwritten.')
    with a.receipt.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
