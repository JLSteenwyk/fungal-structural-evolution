#!/usr/bin/env python3
"""Launch bounded checkpoint PAE closure validation."""
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess,sys,time
import psutil
from readback_checkpoint_pae_closure_v1 import sha
UNIT='fungal-full-atlas-checkpoint-pae-closure-readback-20261220-v1.service'
ROOT=Path('results/structures')
CHECKPOINT=ROOT/'full-atlas-missing-pae-recovery-readback-20261202-v3/source-key-index.sqlite3'
RM=ROOT/'full-atlas-checkpoint-missing-pae-recovery-20261219-v3/dispositions.jsonl.gz'
TM=ROOT/'full-atlas-checkpoint-pae-http-retry-20261220-v1/retry_dispositions.jsonl.gz'
RR=Path('metadata/full_atlas_checkpoint_missing_pae_recovery_20261219_v3.json');TR=Path('metadata/full_atlas_checkpoint_pae_http_retry_20261220_v1.json')
OUT=ROOT/'full-atlas-checkpoint-pae-closure-readback-20261220-v1';RECEIPT=Path('metadata/full_atlas_checkpoint_pae_closure_readback_20261220_v1.json');LAUNCH=Path('metadata/full_atlas_checkpoint_pae_closure_readback_launch_20261220_v1.json');SCRIPT=Path('scripts/readback_checkpoint_pae_closure_v1.py')
def main():
 if any(x.exists() for x in (OUT,RECEIPT,LAUNCH)):raise FileExistsError('Fresh artifacts required')
 cmd=[sys.executable,str(SCRIPT),'--checkpoint',str(CHECKPOINT),'--recovery-receipt',str(RR),'--recovery-manifest',str(RM),'--retry-receipt',str(TR),'--retry-manifest',str(TM),'--output',str(OUT),'--receipt',str(RECEIPT)]
 subprocess.run(['systemd-run','--user','--collect','--unit='+UNIT,'--working-directory='+str(Path.cwd()),'--property=CPUQuota=200%','--property=MemoryMax=16G','--property=MemorySwapMax=0','--setenv=PYTHONUNBUFFERED=1',*cmd],check=True)
 for _ in range(30):
  pid=int(subprocess.check_output(['systemctl','--user','show',UNIT,'-p','MainPID','--value'],text=True))
  if pid:break
  time.sleep(.1)
 if not pid:raise RuntimeError('Service did not start')
 p=psutil.Process(pid);v=dict(unit=UNIT,pid=pid,created=p.create_time(),cmdline=p.cmdline(),checked_utc=datetime.now(timezone.utc).isoformat(),command=cmd,source_hashes={str(x):sha(x) for x in (CHECKPOINT,RM,TM,RR,TR,SCRIPT,Path(__file__))},cgroup_limits=dict(cpu_quota='200%',memory_max_gib=16,memory_swap_max_gib=0),scientific_eligibility=False,scope='Bounded independent PAE recovery/retry closure readback; no biological analysis.')
 with LAUNCH.open('x') as f:json.dump(v,f,indent=2);f.write('\n')
 print(json.dumps(dict(unit=UNIT,pid=pid,launch=str(LAUNCH)),indent=2))
if __name__=='__main__':main()
