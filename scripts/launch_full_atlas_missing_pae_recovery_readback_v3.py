#!/usr/bin/env python3
"""Launch the replacement-aware PAE recovery readback under bounded resources."""
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import time

import psutil

from run_ortholog_pair_guide_comparison import sha


UNIT = 'fungal-full-atlas-missing-pae-recovery-readback-20261202-v3.service'
PLAN = Path('metadata/full_atlas_missing_pae_recovery_readback_wait_plan_20261202_v3.json')
LAUNCH = Path('metadata/full_atlas_missing_pae_recovery_readback_launch_20261202_v3.json')
RESOURCES = Path('metadata/full_atlas_missing_pae_recovery_readback_resources_20261021_v1.json')
EXECUTION = Path('metadata/full_atlas_missing_pae_recovery_readback_execution_20261202_v3.json')
RECEIPT = Path('metadata/full_atlas_missing_pae_recovery_readback_20261202_v3.json')
OUTPUT = Path('results/structures/full-atlas-missing-pae-recovery-readback-20261202-v3')
QUEUE = Path('results/structures/full-atlas-pae-inventory-20261005-v1/missing_afdb_models.jsonl')
PRESERVED = Path('results/structures/full-atlas-missing-pae-retrieval-20261005-v2/retrieval_dispositions.jsonl.gz')
RECOVERY = Path('results/structures/full-atlas-missing-pae-recovery-20261021-v1/recovery_dispositions.jsonl.gz')
PREPARATION = Path('metadata/full_atlas_missing_pae_recovery_preparation_20261021_v1.json')
RECOVERY_RECEIPT = Path('metadata/full_atlas_missing_pae_recovery_20261021_v1.json')
READER = Path('scripts/readback_full_atlas_missing_pae_recovery_v3.py')


def write_new(path, value):
    with path.open('x') as handle:
        json.dump(value, handle, indent=2); handle.write('\n')


def main():
    for path in (PLAN, LAUNCH, EXECUTION, RECEIPT):
        assert not path.exists(), f'Immutable launch artifact already exists: {path}'
    assert not OUTPUT.exists(), f'Fresh output required: {OUTPUT}'
    recovery = json.loads(RECOVERY_RECEIPT.read_text())
    assert recovery['status'] == 'completed_full_atlas_missing_pae_recovery_attempts_pending_independent_readback'
    resource = json.loads(RESOURCES.read_text())
    assert (resource['cpus'], resource['memory_gib'], resource['swap_gib'], resource['gpu']) == (2, 16, 0, False)
    reader = [sys.executable, str(READER), '--queue', str(QUEUE), '--preserved-manifest', str(PRESERVED),
              '--recovery-manifest', str(RECOVERY), '--preparation', str(PREPARATION),
              '--recovery-receipt', str(RECOVERY_RECEIPT), '--output', str(OUTPUT), '--receipt', str(RECEIPT)]
    controller = [sys.executable, 'scripts/run_weighted_fit_controller_software_stage.py', '--resources', str(RESOURCES),
                  '--execution', str(EXECUTION), '--receipt', str(RECEIPT), '--', *reader]
    pins = {str(path): sha(path) for path in (RESOURCES, QUEUE, PRESERVED, RECOVERY, PREPARATION, RECOVERY_RECEIPT,
            Path('scripts/run_weighted_fit_controller_software_stage.py'), READER, Path(__file__))}
    write_new(PLAN, dict(dependencies=[], command=controller, pins=pins,
                          scope='Run a bounded independent PAE recovery readback after recovery completion. It reconciles recovery records as permitted replacements for retained failures; it performs no HTTP retrieval, cache mutation, GPU prediction, homology, or evolutionary inference.'))
    command = ['systemd-run', '--user', '--collect', '--unit=' + UNIT, '--working-directory=' + str(Path.cwd()),
               '--property=CPUQuota=200%', '--property=MemoryMax=16G', '--property=MemorySwapMax=0',
               '--setenv=PYTHONUNBUFFERED=1', '--setenv=OPENBLAS_NUM_THREADS=1', '--setenv=OMP_NUM_THREADS=1',
               '--setenv=MKL_NUM_THREADS=1', sys.executable, 'scripts/run_after_verified_dependencies_v2.py', '--plan', str(PLAN)]
    subprocess.run(command, check=True)
    pid = 0
    for _ in range(20):
        pid = int(subprocess.check_output(['systemctl', '--user', 'show', UNIT, '-p', 'MainPID', '--value'], text=True))
        if pid: break
        time.sleep(.1)
    assert pid > 0
    process = psutil.Process(pid); expected = [sys.executable, 'scripts/run_after_verified_dependencies_v2.py', '--plan', str(PLAN)]
    assert process.cmdline() == expected
    cgroup = subprocess.check_output(['systemctl', '--user', 'show', UNIT, '-p', 'ControlGroup', '--value'], text=True).strip()
    limits = {name: (Path('/sys/fs/cgroup') / cgroup.lstrip('/') / name).read_text().strip() for name in ('cpu.max', 'memory.max', 'memory.swap.max')}
    assert limits == {'cpu.max': '200000 100000', 'memory.max': str(16 * 2**30), 'memory.swap.max': '0'}
    write_new(LAUNCH, dict(unit=UNIT, pid=pid, created=process.create_time(), cmdline=process.cmdline(), plan=str(PLAN),
                            plan_sha256=sha(PLAN), checked_utc=datetime.now(timezone.utc).isoformat(), actual_cgroup_limits=limits,
                            systemd_launch_command=command, scientific_eligibility=False,
                            scope='Bounded replacement-aware independent PAE recovery readback; no biological analysis.'))
    print(json.dumps(dict(unit=UNIT, pid=pid, launch=str(LAUNCH)), indent=2))


if __name__ == '__main__': main()
