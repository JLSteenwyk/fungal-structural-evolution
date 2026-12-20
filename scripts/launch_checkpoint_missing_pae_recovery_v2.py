#!/usr/bin/env python3
"""Launch v2 checkpoint-missing PAE recovery after cache reconciliation."""
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import time
import psutil
from recover_missing_pae_from_checkpoint_v1 import sha

TAG='20261219-v2'
UNIT=f'fungal-full-atlas-checkpoint-missing-pae-recovery-{TAG}.service'
CHECKPOINT=Path('results/structures/full-atlas-missing-pae-recovery-readback-20261202-v3/source-key-index.sqlite3')
CACHE=Path('data/structures/pae-completed-source-20261005-v2')
OUTPUT=Path(f'results/structures/full-atlas-checkpoint-missing-pae-recovery-{TAG}')
RECEIPT=Path(f'metadata/full_atlas_checkpoint_missing_pae_recovery_{TAG.replace("-", "_")}.json')
LAUNCH=Path(f'metadata/full_atlas_checkpoint_missing_pae_recovery_launch_{TAG.replace("-", "_")}.json')
SCRIPT=Path('scripts/recover_missing_pae_from_checkpoint_v1.py')

def main():
    if any(x.exists() for x in (OUTPUT, RECEIPT, LAUNCH)): raise FileExistsError('Fresh artifacts required')
    cmd=[sys.executable,str(SCRIPT),'--checkpoint',str(CHECKPOINT),'--cache',str(CACHE),'--output',str(OUTPUT),'--receipt',str(RECEIPT),'--http-workers','2','--window','64','--minimum-free-gib','1024']
    subprocess.run(['systemd-run','--user','--collect','--unit='+UNIT,'--working-directory='+str(Path.cwd()),'--property=CPUQuota=200%','--property=MemoryMax=16G','--property=MemorySwapMax=0','--setenv=PYTHONUNBUFFERED=1',*cmd],check=True)
    for _ in range(30):
        pid=int(subprocess.check_output(['systemctl','--user','show',UNIT,'-p','MainPID','--value'],text=True))
        if pid: break
        time.sleep(.1)
    if not pid: raise RuntimeError('Service did not start')
    p=psutil.Process(pid)
    record=dict(unit=UNIT,pid=pid,created=p.create_time(),cmdline=p.cmdline(),checked_utc=datetime.now(timezone.utc).isoformat(),command=cmd,source_hashes={str(x):sha(x) for x in (CHECKPOINT,SCRIPT,Path(__file__))},cgroup_limits=dict(cpu_quota='200%',memory_max_gib=16,memory_swap_max_gib=0),scientific_eligibility=False,scope='Bounded cache-reconciled PAE recovery; existing receipts are retained and only absent targets request HTTP data.')
    with LAUNCH.open('x') as f: json.dump(record,f,indent=2); f.write('\n')
    print(json.dumps(dict(unit=UNIT,pid=pid,launch=str(LAUNCH)),indent=2))
if __name__=='__main__': main()
