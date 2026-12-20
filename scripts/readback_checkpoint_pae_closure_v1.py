#!/usr/bin/env python3
"""Validate checkpoint PAE recovery and its HTTP retry into a final ledger."""
import argparse, gzip, hashlib, json, math, shutil, sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def key(m):return f"{m['model_id']}-v{m['version']}"
def verify(row):
 m,r=row['model'],row['receipt']
 if row.get('status')!='retrieval_verified' or set(row)!={'model','status','receipt_path','receipt_sha256','receipt'}:raise ValueError('Invalid success row')
 if r.get('status')!='verified' or any(r.get(x)!=m.get(x) for x in ('model_id','version','sequence_sha256','length')) or r.get('url')!=m.get('pae_url'):raise ValueError('Receipt identity mismatch')
 rp=Path(row['receipt_path']);matrix=Path(r['path'])
 if sha(rp)!=row['receipt_sha256'] or json.loads(rp.read_text())!=r or sha(matrix)!=r['gzip_sha256'] or matrix.stat().st_size!=r['compressed_bytes']:raise ValueError('Receipt or matrix digest mismatch')
 raw=gzip.decompress(matrix.read_bytes())
 if len(raw)!=r['json_bytes'] or hashlib.sha256(raw).hexdigest()!=r['json_sha256']:raise ValueError('PAE JSON digest mismatch')
 body=json.loads(raw)
 if not isinstance(body,list) or len(body)!=1 or not isinstance(body[0],dict):raise ValueError('Invalid PAE container')
 values,maximum=body[0].get('predicted_aligned_error'),body[0].get('max_predicted_aligned_error')
 if not isinstance(values,list) or len(values)!=m['length'] or not isinstance(maximum,(int,float)) or not math.isfinite(maximum) or maximum<=0:raise ValueError('Invalid PAE dimensions')
 cells=0
 for line in values:
  if not isinstance(line,list) or len(line)!=m['length']:raise ValueError('Non-square PAE')
  for v in line:
   if not isinstance(v,(int,float)) or not math.isfinite(v) or v<0 or v>maximum+.51:raise ValueError('Invalid PAE value')
   cells+=1
 return r['compressed_bytes'],r['json_bytes'],cells
def rows(p):
 with gzip.open(p,'rt') as f:
  for line in f:
   if not line.endswith('\n'):raise ValueError('Partial manifest row')
   yield json.loads(line)
def main():
 p=argparse.ArgumentParser();p.add_argument('--checkpoint',type=Path,required=True);p.add_argument('--recovery-receipt',type=Path,required=True);p.add_argument('--recovery-manifest',type=Path,required=True);p.add_argument('--retry-receipt',type=Path,required=True);p.add_argument('--retry-manifest',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--receipt',type=Path,required=True);a=p.parse_args()
 if a.output.exists() or a.receipt.exists():raise FileExistsError('Fresh output and receipt required')
 recovery,retry=json.loads(a.recovery_receipt.read_text()),json.loads(a.retry_receipt.read_text())
 if recovery.get('status')!='completed_checkpoint_missing_pae_recovery_pending_readback' or retry.get('status')!='completed_checkpoint_pae_http_retry_pending_independent_readback':raise ValueError('Completed recovery and retry receipts required')
 a.output.mkdir(parents=True);db=a.output/'source-key-index.sqlite3';shutil.copy2(a.checkpoint,db);con=sqlite3.connect(db)
 counts,errors=Counter(),Counter();cbytes=jbytes=cells=0
 try:
  initial=dict(con.execute('select state,count(*) from source group by state'))
  if initial.get('missing')!=recovery['expected_models']:raise ValueError('Checkpoint missing census differs')
  failures=set()
  for row in rows(a.recovery_manifest):
   m=row.get('model');found=con.execute('select model,state from source where k=?',(key(m),)).fetchone() if isinstance(m,dict) else None
   if found is None or found[1]!='missing' or json.loads(found[0])!=m:raise ValueError('Recovery row differs from checkpoint missing target')
   if row.get('status')=='retrieval_verified':
    x,y,z=verify(row);cbytes+=x;jbytes+=y;cells+=z;state='checkpoint_verified';counts['verified']+=1
   elif row.get('status')=='retrieval_failed' and row.get('error_type')=='HTTPError':state='checkpoint_failed';failures.add(key(m));counts['failed']+=1;errors['HTTPError']+=1
   else:raise ValueError('Invalid recovery disposition')
   con.execute('update source set state=? where k=?',(state,key(m)))
  if sum(counts.values())!=recovery['expected_models'] or counts['failed']!=recovery['counts']['failed']:raise ValueError('Recovery census differs')
  retry_count=0
  for row in rows(a.retry_manifest):
   m=row.get('model');found=con.execute('select model,state from source where k=?',(key(m),)).fetchone() if isinstance(m,dict) else None
   if found is None or found[1]!='checkpoint_failed' or json.loads(found[0])!=m or key(m) not in failures:raise ValueError('Retry row does not replace a checkpoint HTTP failure')
   x,y,z=verify(row);cbytes+=x;jbytes+=y;cells+=z;con.execute('update source set state=? where k=?',('retry_verified',key(m)));retry_count+=1
  if retry_count!=retry['expected_models'] or retry_count!=counts['failed'] or retry['counts'].get('failed',0)!=0:raise ValueError('Retry census differs')
  con.commit();final=dict(con.execute('select state,count(*) from source group by state'))
  if final.get('missing',0) or final.get('checkpoint_failed',0):raise ValueError('Unclosed source dispositions')
  result=dict(status='passed_checkpoint_pae_recovery_retry_closure',checked_utc=datetime.now(timezone.utc).isoformat(),expected_models=sum(final.values()),checkpoint_states=initial,checkpoint_recovery_dispositions=dict(counts),retry_dispositions=dict(verified=retry_count),final_states=final,verified_compressed_bytes=cbytes,verified_json_bytes=jbytes,verified_directional_entries=cells,source_hashes={str(x):sha(x) for x in (a.checkpoint,a.recovery_receipt,a.recovery_manifest,a.retry_receipt,a.retry_manifest,Path(__file__))},scientific_eligibility=False,gpu=False,new_predictions=0,scope='Independent closure validation of every checkpoint-missing recovery and its explicit HTTP retry. Earlier checkpoint states are retained as the provenance boundary; this stage does not perform biological inference.')
  with a.receipt.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
  print(json.dumps(result,indent=2))
 finally:con.close()
if __name__=='__main__':main()
