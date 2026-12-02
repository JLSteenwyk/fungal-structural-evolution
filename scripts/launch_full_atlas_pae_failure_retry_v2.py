#!/usr/bin/env python3
"""Queue the bounded final-failure PAE retry after replacement-aware readback."""
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import time
import psutil

from run_after_verified_dependencies import live
from run_ortholog_pair_guide_comparison import sha

UNIT='fungal-full-atlas-pae-failure-retry-20261202-v2.service'
PLAN=Path('metadata/full_atlas_pae_failure_retry_wait_plan_20261202_v2.json')
LAUNCH=Path('metadata/full_atlas_pae_failure_retry_launch_20261202_v2.json')
RESOURCES=Path('metadata/full_atlas_pae_failure_retry_resources_20261021_v1.json')
EXECUTION=Path('metadata/full_atlas_pae_failure_retry_execution_20261202_v2.json')
RECEIPT=Path('metadata/full_atlas_pae_failure_retry_20261202_v2.json')
OUTPUT=Path('results/structures/full-atlas-pae-failure-retry-20261202-v2')
READER_LAUNCH=Path('metadata/full_atlas_missing_pae_recovery_readback_launch_20261202_v3.json')
QUEUE=Path('results/structures/full-atlas-pae-inventory-20261005-v1/missing_afdb_models.jsonl')
PRESERVED=Path('results/structures/full-atlas-missing-pae-retrieval-20261005-v2/retrieval_dispositions.jsonl.gz')
RECOVERY=Path('results/structures/full-atlas-missing-pae-recovery-20261021-v1/recovery_dispositions.jsonl.gz')
READBACK=Path('metadata/full_atlas_missing_pae_recovery_readback_20261202_v3.json')


def write_new(path, value):
    with path.open('x') as handle: json.dump(value,handle,indent=2);handle.write('\n')


def main():
    for path in (PLAN,LAUNCH,EXECUTION,RECEIPT): assert not path.exists(), f'Immutable launch artifact already exists: {path}'
    assert not OUTPUT.exists(), f'Fresh output required: {OUTPUT}'
    producer=json.loads(READER_LAUNCH.read_text());assert live(producer),'Require the exact readback to be live when queueing this handoff'
    resource=json.loads(RESOURCES.read_text());assert (resource['cpus'],resource['memory_gib'],resource['swap_gib'],resource['http_workers'],resource['future_window'])==(1,8,0,1,1)
    retry=[sys.executable,'scripts/retry_full_atlas_pae_failures_v2.py','--queue',str(QUEUE),'--preserved-manifest',str(PRESERVED),'--recovery-manifest',str(RECOVERY),'--readback-receipt',str(READBACK),'--cache','data/structures/pae','--output',str(OUTPUT),'--receipt',str(RECEIPT),'--http-workers','1','--future-window','1','--emergency-free-gib',str(resource['emergency_free_disk_gib']),'--max-new-cache-bytes',str(resource['maximum_new_cache_bytes'])]
    controller=[sys.executable,'scripts/run_weighted_fit_controller_software_stage.py','--resources',str(RESOURCES),'--execution',str(EXECUTION),'--receipt',str(RECEIPT),'--',*retry]
    pins={str(path):sha(path) for path in (READER_LAUNCH,RESOURCES,QUEUE,PRESERVED,RECOVERY,Path('scripts/run_after_verified_dependencies_v2.py'),Path('scripts/run_weighted_fit_controller_software_stage.py'),Path('scripts/retry_full_atlas_pae_failures_v2.py'),Path('scripts/prepare_full_atlas_pae_failure_retry_v2.py'),Path('scripts/retrieve_marker_pae.py'),Path(__file__))}
    write_new(PLAN,dict(dependencies=[str(READER_LAUNCH)],command=controller,pins=pins,scope='Wait for the exact successful replacement-aware PAE readback, then serially retry only its final explicit failures. No GPU prediction, paid service, biological inference, or replacement of verified cache records.'))
    command=['systemd-run','--user','--collect','--unit='+UNIT,'--working-directory='+str(Path.cwd()),'--property=CPUQuota=100%','--property=MemoryMax=8G','--property=MemorySwapMax=0','--setenv=PYTHONUNBUFFERED=1','--setenv=OPENBLAS_NUM_THREADS=1','--setenv=OMP_NUM_THREADS=1','--setenv=MKL_NUM_THREADS=1',sys.executable,'scripts/run_after_verified_dependencies_v2.py','--plan',str(PLAN)]
    subprocess.run(command,check=True);pid=0
    for _ in range(20):
        pid=int(subprocess.check_output(['systemctl','--user','show',UNIT,'-p','MainPID','--value'],text=True))
        if pid:break
        time.sleep(.1)
    assert pid>0; process=psutil.Process(pid);expected=[sys.executable,'scripts/run_after_verified_dependencies_v2.py','--plan',str(PLAN)];assert process.cmdline()==expected
    cgroup=subprocess.check_output(['systemctl','--user','show',UNIT,'-p','ControlGroup','--value'],text=True).strip()
    limits={k:(Path('/sys/fs/cgroup')/cgroup.lstrip('/')/k).read_text().strip() for k in ('cpu.max','memory.max','memory.swap.max')}
    assert limits=={'cpu.max':'100000 100000','memory.max':str(8*2**30),'memory.swap.max':'0'}
    write_new(LAUNCH,dict(unit=UNIT,pid=pid,created=process.create_time(),cmdline=process.cmdline(),plan=str(PLAN),plan_sha256=sha(PLAN),checked_utc=datetime.now(timezone.utc).isoformat(),actual_cgroup_limits=limits,systemd_launch_command=command,scientific_eligibility=False,scope='Bounded dependency waiter for a serial final-explicit-failure PAE retry; not biological analysis.'))
    print(json.dumps(dict(unit=UNIT,pid=pid,launch=str(LAUNCH)),indent=2))


if __name__=='__main__':main()
