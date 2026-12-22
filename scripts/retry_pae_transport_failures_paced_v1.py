#!/usr/bin/env python3
"""Serial, paced retry for explicit PAE transport failures."""
import argparse,gzip,hashlib,io,json,time
from collections import Counter
from datetime import datetime,timezone
from pathlib import Path
from retrieve_marker_pae import retrieve
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def key(m):return f"{m['model_id']}-v{m['version']}"
def main():
 p=argparse.ArgumentParser();p.add_argument('--source-receipt',type=Path,required=True);p.add_argument('--source-manifest',type=Path,required=True);p.add_argument('--cache',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--receipt',type=Path,required=True);p.add_argument('--delay-seconds',type=float,default=1.0);a=p.parse_args();a.cache=a.cache.resolve()
 if a.output.exists() or a.receipt.exists():raise FileExistsError('Fresh output and receipt required')
 source=json.loads(a.source_receipt.read_text())
 if source.get('status')!='completed_pae_closure_failure_retry_pending_readback':raise ValueError('Completed source retry required')
 targets=[]
 with gzip.open(a.source_manifest,'rt') as f:
  for line in f:
   r=json.loads(line)
   if r.get('status')=='retrieval_failed':targets.append(r['model'])
 if len(targets)!=source['counts']['failed'] or len({key(m) for m in targets})!=len(targets):raise ValueError('Failure census differs')
 a.output.mkdir(parents=True);queue=a.output/'retry_models.jsonl';queue.write_text(''.join(json.dumps(m,separators=(',',':'))+'\n' for m in targets))
 counts=Counter();errors=Counter();started=time.monotonic();manifest=a.output/'retry_dispositions.jsonl.gz'
 def state():
  (a.output/'state.json').write_text(json.dumps(dict(stage='paced_transport_retry',expected_models=len(targets),counts=dict(counts),error_types=dict(errors),elapsed_seconds=time.monotonic()-started,delay_seconds=a.delay_seconds),indent=2)+'\n')
 state()
 with manifest.open('xb') as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0) as gz,io.TextIOWrapper(gz,encoding='utf-8',newline='') as out:
  for m in targets:
   counts['attempted']+=1;d=a.cache/m['sequence_sha256'][:2];d.mkdir(exist_ok=True);rp=d/f'{key(m)}.receipt.json'
   try:
    if rp.exists():raise RuntimeError('Target unexpectedly has a receipt')
    r=retrieve(m,d)
    if r.get('status')!='verified' or any(r.get(x)!=m[x] for x in ('model_id','version','sequence_sha256','length')):raise ValueError('Retriever identity mismatch')
    rp=Path(r['path']).with_name(f'{key(m)}.receipt.json');counts['verified']+=1;row=dict(model=m,status='retrieval_verified',receipt_path=str(rp),receipt_sha256=sha(rp),receipt=r)
   except Exception as e:errors[type(e).__name__]+=1;counts['failed']+=1;row=dict(model=m,status='retrieval_failed',error_type=type(e).__name__,error=str(e))
   out.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
   if counts['attempted']%100==0:out.flush();state()
   time.sleep(a.delay_seconds)
 if counts['attempted']!=len(targets):raise ValueError('Retry census differs')
 result=dict(status='completed_paced_pae_transport_retry_pending_readback',checked_utc=datetime.now(timezone.utc).isoformat(),expected_models=len(targets),counts=dict(counts),error_types=dict(errors),source_receipt_sha256=sha(a.source_receipt),source_manifest_sha256=sha(a.source_manifest),retry_manifest_sha256=sha(manifest),source_hashes={str(Path(__file__)):sha(__file__)},scientific_eligibility=False,gpu=False,new_predictions=0,scope='One serial, paced retry per explicit PAE transport failure; no existing verified record may be overwritten.')
 with a.receipt.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
 state();print(json.dumps(result,indent=2))
if __name__=='__main__':main()
