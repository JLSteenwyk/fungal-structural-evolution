#!/usr/bin/env python3
"""Launch a bounded retry of 145 checkpoint PAE HTTP failures."""
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import time
import psutil
from retry_checkpoint_pae_failures_v1 import sha

UNIT='fungal-full-atlas-checkpoint-pae-http-retry-20261220-v1.service'
SOURCE_RECEIPT=Path('metadata/full_atlas_checkpoint_missing_pae_recovery_20261219_v3.json')
SOURCE_MANIFEST=Path('results/structures/full-atlas-checkpoint-missing-pae-recovery-20261219-v3/dispositions.jsonl.gz')
CACHE=Path('data/structures/pae-completed-source-20261005-v2')
OUTPUT=Path('results/structures/full-atlas-checkpoint-pae-http-retry-20261220-v1')
RECEIPT=Path('metadata/full_atlas_checkpoint_pae_http_retry_20261220_v1.json')
LAUNCH=Path('metadata/full_atlas_checkpoint_pae_http_retry_launch_20261220_v1.json')
SCRIPT=Path('scripts/retry_checkpoint_pae_failures_v1.py')
def main():
    if any(x.exists() for x in (OUTPUT,RECEIPT,LAUNCH)):raise FileExistsError('Fresh artifacts required')
    cmd=[sys.executable,str(SCRIPT),'--source-receipt',str(SOURCE_RECEIPT),'--source-manifest',str(SOURCE_MANIFEST),'--cache',str(CACHE),'--output',str(OUTPUT),'--receipt',str(RECEIPT),'--http-workers','2']
    subprocess.run(['systemd-run','--user','--collect','--unit='+UNIT,'--working-directory='+str(Path.cwd()),'--property=CPUQuota=200%','--property=MemoryMax=16G','--property=MemorySwapMax=0','--setenv=PYTHONUNBUFFERED=1',*cmd],check=True)
    for _ in range(30):
        pid=int(subprocess.check_output(['systemctl','--user','show',UNIT,'-p','MainPID','--value'],text=True))
        if pid:break
        time.sleep(.1)
    if not pid:raise RuntimeError('Retry service did not start')
    p=psutil.Process(pid);record=dict(unit=UNIT,pid=pid,created=p.create_time(),cmdline=p.cmdline(),checked_utc=datetime.now(timezone.utc).isoformat(),command=cmd,source_hashes={str(x):sha(x) for x in (SOURCE_RECEIPT,SOURCE_MANIFEST,SCRIPT,Path(__file__))},cgroup_limits=dict(cpu_quota='200%',memory_max_gib=16,memory_swap_max_gib=0),scientific_eligibility=False,scope='Bounded explicit HTTP-only PAE retry; no GPU or high-memory computation.')
    with LAUNCH.open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps(dict(unit=UNIT,pid=pid,launch=str(LAUNCH)),indent=2))
if __name__=='__main__':main()
