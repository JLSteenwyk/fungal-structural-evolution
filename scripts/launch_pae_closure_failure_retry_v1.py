#!/usr/bin/env python3
"""Launch bounded retry of explicit PAE closure failures."""
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess,sys,time
import psutil
from retry_pae_closure_failures_v1 import sha
UNIT='fungal-full-atlas-pae-closure-failure-retry-20261221-v1.service';ROOT=Path('results/structures')
CLOSURE=Path('metadata/full_atlas_checkpoint_pae_closure_readback_20261220_v1.json');LEDGER=ROOT/'full-atlas-checkpoint-pae-closure-readback-20261220-v1/source-key-index.sqlite3';CACHE=Path('data/structures/pae-completed-source-20261005-v2');OUT=ROOT/'full-atlas-pae-closure-failure-retry-20261221-v1';RECEIPT=Path('metadata/full_atlas_pae_closure_failure_retry_20261221_v1.json');LAUNCH=Path('metadata/full_atlas_pae_closure_failure_retry_launch_20261221_v1.json');SCRIPT=Path('scripts/retry_pae_closure_failures_v1.py')
def main():
 if any(x.exists() for x in (OUT,RECEIPT,LAUNCH)):raise FileExistsError('Fresh artifacts required')
 cmd=[sys.executable,str(SCRIPT),'--closure-receipt',str(CLOSURE),'--ledger',str(LEDGER),'--cache',str(CACHE),'--output',str(OUT),'--receipt',str(RECEIPT),'--http-workers','2']
 subprocess.run(['systemd-run','--user','--collect','--unit='+UNIT,'--working-directory='+str(Path.cwd()),'--property=CPUQuota=200%','--property=MemoryMax=16G','--property=MemorySwapMax=0','--setenv=PYTHONUNBUFFERED=1',*cmd],check=True)
 for _ in range(30):
  pid=int(subprocess.check_output(['systemctl','--user','show',UNIT,'-p','MainPID','--value'],text=True))
  if pid:break
  time.sleep(.1)
 if not pid:raise RuntimeError('Service did not start')
 p=psutil.Process(pid);v=dict(unit=UNIT,pid=pid,created=p.create_time(),cmdline=p.cmdline(),checked_utc=datetime.now(timezone.utc).isoformat(),command=cmd,source_hashes={str(x):sha(x) for x in (CLOSURE,LEDGER,SCRIPT,Path(__file__))},cgroup_limits=dict(cpu_quota='200%',memory_max_gib=16,memory_swap_max_gib=0),scientific_eligibility=False,scope='Bounded retry of 33,545 explicit PAE closure failures; no GPU or high-memory work.')
 with LAUNCH.open('x') as f:json.dump(v,f,indent=2);f.write('\n')
 print(json.dumps(dict(unit=UNIT,pid=pid,launch=str(LAUNCH)),indent=2))
if __name__=='__main__':main()
