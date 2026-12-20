#!/usr/bin/env python3
"""Launch bounded retrieval for models absent from the interrupted PAE audit."""
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import time

import psutil

from recover_missing_pae_from_checkpoint_v1 import sha

UNIT = 'fungal-full-atlas-checkpoint-missing-pae-recovery-20261219-v1.service'
CHECKPOINT = Path('results/structures/full-atlas-missing-pae-recovery-readback-20261202-v3/source-key-index.sqlite3')
CACHE = Path('data/structures/pae-completed-source-20261005-v2')
OUTPUT = Path('results/structures/full-atlas-checkpoint-missing-pae-recovery-20261219-v1')
RECEIPT = Path('metadata/full_atlas_checkpoint_missing_pae_recovery_20261219_v1.json')
LAUNCH = Path('metadata/full_atlas_checkpoint_missing_pae_recovery_launch_20261219_v1.json')
SCRIPT = Path('scripts/recover_missing_pae_from_checkpoint_v1.py')

def main():
    if any(p.exists() for p in (OUTPUT, RECEIPT, LAUNCH)): raise FileExistsError('Fresh recovery artifacts required')
    if not CHECKPOINT.is_file() or not CACHE.is_dir(): raise FileNotFoundError('Checkpoint and PAE cache required')
    cmd = [sys.executable, str(SCRIPT), '--checkpoint', str(CHECKPOINT), '--cache', str(CACHE), '--output', str(OUTPUT), '--receipt', str(RECEIPT), '--http-workers', '2', '--window', '64', '--minimum-free-gib', '1024']
    run = ['systemd-run', '--user', '--collect', '--unit='+UNIT, '--working-directory='+str(Path.cwd()), '--property=CPUQuota=200%', '--property=MemoryMax=16G', '--property=MemorySwapMax=0', '--setenv=PYTHONUNBUFFERED=1', *cmd]
    subprocess.run(run, check=True)
    for _ in range(30):
        pid = int(subprocess.check_output(['systemctl','--user','show',UNIT,'-p','MainPID','--value'], text=True))
        if pid: break
        time.sleep(.1)
    if not pid: raise RuntimeError('Recovery service did not start')
    p = psutil.Process(pid)
    value = dict(unit=UNIT, pid=pid, created=p.create_time(), cmdline=p.cmdline(), checked_utc=datetime.now(timezone.utc).isoformat(), command=cmd, source_hashes={str(x):sha(x) for x in (CHECKPOINT, SCRIPT, Path(__file__))}, cgroup_limits={'cpu_quota':'200%','memory_max_gib':16,'memory_swap_max_gib':0}, scientific_eligibility=False, scope='Bounded targeted retrieval from an immutable readback checkpoint; no high-memory phylogeny or GPU workload.')
    with LAUNCH.open('x') as out: json.dump(value, out, indent=2); out.write('\n')
    print(json.dumps(dict(unit=UNIT,pid=pid,launch=str(LAUNCH)), indent=2))

if __name__ == '__main__': main()
