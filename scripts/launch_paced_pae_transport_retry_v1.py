#!/usr/bin/env python3
"""Launch the conservative PAE transport retry."""
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess,sys,time
import psutil
from retry_pae_transport_failures_paced_v1 import sha
U='fungal-full-atlas-paced-pae-transport-retry-20261222-v1.service';R=Path('results/structures');SR=Path('metadata/full_atlas_pae_closure_failure_retry_20261221_v1.json');SM=R/'full-atlas-pae-closure-failure-retry-20261221-v1/retry_dispositions.jsonl.gz';C=Path('data/structures/pae-completed-source-20261005-v2');O=R/'full-atlas-paced-pae-transport-retry-20261222-v1';RC=Path('metadata/full_atlas_paced_pae_transport_retry_20261222_v1.json');L=Path('metadata/full_atlas_paced_pae_transport_retry_launch_20261222_v1.json');S=Path('scripts/retry_pae_transport_failures_paced_v1.py')
def main():
 if any(x.exists() for x in (O,RC,L)):raise FileExistsError('Fresh artifacts required')
 cmd=[sys.executable,str(S),'--source-receipt',str(SR),'--source-manifest',str(SM),'--cache',str(C),'--output',str(O),'--receipt',str(RC),'--delay-seconds','1']
 subprocess.run(['systemd-run','--user','--collect','--unit='+U,'--working-directory='+str(Path.cwd()),'--property=CPUQuota=100%','--property=MemoryMax=8G','--property=MemorySwapMax=0','--setenv=PYTHONUNBUFFERED=1',*cmd],check=True)
 for _ in range(30):
  pid=int(subprocess.check_output(['systemctl','--user','show',U,'-p','MainPID','--value'],text=True))
  if pid:break
  time.sleep(.1)
 if not pid:raise RuntimeError('Service did not start')
 p=psutil.Process(pid);v=dict(unit=U,pid=pid,created=p.create_time(),cmdline=p.cmdline(),checked_utc=datetime.now(timezone.utc).isoformat(),command=cmd,source_hashes={str(x):sha(x) for x in (SR,SM,S,Path(__file__))},cgroup_limits=dict(cpu_quota='100%',memory_max_gib=8,memory_swap_max_gib=0),scientific_eligibility=False,scope='One-worker paced PAE transport retry with one-second inter-request delay.')
 with L.open('x') as f:json.dump(v,f,indent=2);f.write('\n')
 print(json.dumps(dict(unit=U,pid=pid,launch=str(L)),indent=2))
if __name__=='__main__':main()
