#!/usr/bin/env python3
"""Report live execution state without changing any project artifact."""
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile
import time


ROOT = Path(__file__).resolve().parents[1]


def matched_edges(root=ROOT):
    """Only report published receipts and progress markers. Hash checks are separate."""
    path = root/'results/seagate/structural_comparisons/matched-edges-v1'
    if not path.is_dir():
        return None
    observed = {}
    for name in ('profiles', 'coverage', 'comparisons', 'screen', 'audit'):
        receipt = path/(name+'.json')
        if receipt.is_file():
            observed[name] = json.loads(receipt.read_text())['summary']
    return dict(directory=str(path), receipts=observed,
                profile_blocks=len(list((path/'profiles').glob('*.json'))),
                comparison_batches=len(list((path/'comparisons').glob('batch-*.json'))),
                expected_batches=80, scope='Receipt status only. Run scripts/check_matched_edges_v1.py to verify.')


def branch_validation(root=ROOT):
    """Show only the corrected tip replay and completed mask receipts."""
    path = root/'results/seagate/structural_comparisons/branch-validation-v1'
    if not path.is_dir():
        return None
    stages = ('census','tips','trees','root-audit','validation','pooled','small','masks','mask-fits','final')
    return dict(directory=str(path),
                receipts={s:json.loads((path/(s+'.json')).read_text())['summary']
                          for s in stages if (path/(s+'.json')).is_file()},
                tip_batches=len(list((path/'tips-replay').glob('choices-*.json'))),
                expected_tip_batches=64,
                mask_batches=len(list((path/'masks').glob('pairs-*.json'))),
                expected_mask_batches=80,
                scope='Receipt status only. See docs/branch-validation-v1.md for restart and checks.')


def project_storage(root=ROOT):
    """Check distinct filesystems without writing or creating a fallback directory."""
    result = {}
    for label, location in [('project', root), ('seagate', root/'results'/'seagate')]:
        try:
            if not location.is_dir():
                result[label] = dict(available=False)
                continue
            free = shutil.disk_usage(location).free
            result[label] = dict(available=True, free_bytes=free, free_gib=round(free/2**30, 1),
                                 separate_from_project=location.stat().st_dev != root.stat().st_dev)
        except OSError as error:
            result[label] = dict(available=False, error=type(error).__name__)
    return result


def host_memory(meminfo_path=Path('/proc/meminfo')):
    """Return Linux RAM/swap capacity and headroom from MemAvailable."""
    fields = {}
    for line in meminfo_path.read_text().splitlines():
        key, value = line.split(':', 1)
        fields[key] = int(value.split()[0]) * 1024
    required = ('MemTotal', 'MemAvailable', 'SwapTotal', 'SwapFree')
    if any(key not in fields for key in required):
        raise ValueError('incomplete meminfo')
    return {
        'ram_total_bytes': fields['MemTotal'],
        'ram_available_bytes': fields['MemAvailable'],
        'ram_available_fraction': fields['MemAvailable'] / fields['MemTotal'],
        'swap_total_bytes': fields['SwapTotal'],
        'swap_free_bytes': fields['SwapFree'],
        'swap_used_bytes': fields['SwapTotal'] - fields['SwapFree'],
        'scope': ('Host-level Linux memory observation, including processes outside Slurm. '
                  'It is not a reservation or an OOM prediction.'),
    }


def memory_advisory(observation):
    """Classify memory headroom without treating host counters as a reservation."""
    available = observation['ram_available_fraction']
    swap_total = observation['swap_total_bytes']
    swap_used = observation['swap_used_bytes']
    swap_fraction = swap_used / swap_total if swap_total else 0.0
    if available < .10:
        severity = 'critical'
        recommendation = ('Do not admit additional memory-intensive work until host RAM headroom '
                          'has recovered; inspect active consumers and OOM events first.')
    elif available < .20 or swap_fraction >= .95:
        severity = 'warning'
        recommendation = ('Avoid admitting additional memory-intensive work without an explicit '
                          'headroom check; saturated swap can increase latency and OOM risk.')
    else:
        severity = 'normal'
        recommendation = ('Host-level counters show usable headroom, but they do not reserve RAM '
                          'for unmanaged processes or guarantee an OOM-free admission.')
    return {
        'severity': severity,
        'ram_available_fraction': available,
        'swap_used_fraction': swap_fraction,
        'recommendation': recommendation,
        'scope': ('Threshold-based operational advisory only; it does not establish a safe '
                  'resource allocation or predict an out-of-memory event.'),
    }


def unit(name):
    result = subprocess.run(
        ['systemctl', '--user', 'show', name, '-p', 'ActiveState', '-p', 'SubState', '-p', 'MainPID'],
        text=True, capture_output=True, check=False)
    fields = dict(line.split('=', 1) for line in result.stdout.splitlines() if '=' in line)
    return dict(unit=name, present=result.returncode == 0 and bool(fields), **fields)


def recovery_with_projection(value):
    """Add a non-binding linear queue projection when state counters permit it."""
    if not isinstance(value, dict):
        return value
    counts = value.get('counts')
    expected = value.get('expected_models')
    elapsed = value.get('elapsed_seconds')
    if not isinstance(counts, dict) or not isinstance(expected, int) or expected < 1:
        return value
    attempted = counts.get('attempted')
    if (not isinstance(attempted, int) or attempted < 1 or attempted > expected
            or not isinstance(elapsed, (int, float)) or elapsed <= 0):
        return value
    rate = attempted / elapsed
    remaining = expected - attempted
    value = dict(value)
    value['linear_queue_projection_advisory'] = {
        'attempts_per_second': rate,
        'remaining_queue_records': remaining,
        'remaining_seconds_at_observed_average': remaining / rate,
        'remaining_days_at_observed_average': remaining / rate / 86400,
        'assumptions': ('Linear extrapolation from all completed recovery attempts so far, including failures. '
                        'It excludes any later serial retry, readback, lineage closure, outages, and changes in '
                        'remote-service behavior; it is not a completion guarantee.'),
    }
    return value


def source_index_progress(path, started_epoch=None, now_epoch=None):
    """Read bounded disposition counts from a live reader index, if available."""
    if not path.exists():
        return {'state': 'not_started_or_unavailable'}
    try:
        connection = sqlite3.connect(f'file:{path}?mode=ro', uri=True, timeout=.1)
        try:
            counts = dict(connection.execute('SELECT state, COUNT(*) FROM source GROUP BY state'))
        finally:
            connection.close()
    except sqlite3.Error as error:
        return {'state': 'temporarily_unreadable', 'error_type': type(error).__name__}
    expected = sum(counts.values())
    indexed = expected - counts.get('missing', 0)
    result = {
        'state': 'live_source_index_advisory', 'expected_models': expected,
        'indexed_dispositions': indexed, 'indexed_fraction': indexed / expected if expected else None,
        'states': counts,
        'scope': ('A read-only SQLite count of source-key states written by the active reader. '
                  'It is a progress observation, not a successful integrity-readback receipt.'),
    }
    now_epoch = time.time() if now_epoch is None else now_epoch
    if (isinstance(started_epoch, (int, float)) and indexed > 0 and expected >= indexed
            and now_epoch > started_epoch):
        elapsed = now_epoch - started_epoch
        rate = indexed / elapsed
        remaining = expected - indexed
        result['linear_progress_projection_advisory'] = {
            'indexed_records_per_second': rate,
            'elapsed_seconds_since_service_launch': elapsed,
            'remaining_records': remaining,
            'remaining_seconds_at_observed_average': remaining / rate,
            'remaining_days_at_observed_average': remaining / rate / 86400,
            'assumptions': ('A linear projection from all indexed dispositions since the current '
                            'service launch. Record size and validation cost vary substantially; '
                            'this excludes the final retry and closure stages and is not an ETA guarantee.'),
        }
    return result


def self_test():
    projected = recovery_with_projection({
        'counts': {'attempted': 50}, 'expected_models': 100, 'elapsed_seconds': 25,
    })
    assert projected['linear_queue_projection_advisory']['attempts_per_second'] == 2
    assert projected['linear_queue_projection_advisory']['remaining_seconds_at_observed_average'] == 25
    assert 'linear_queue_projection_advisory' not in recovery_with_projection({
        'counts': {'attempted': 0}, 'expected_models': 100, 'elapsed_seconds': 25,
    })
    with tempfile.TemporaryDirectory() as temporary:
        test_root = Path(temporary)
        assert not project_storage(test_root)['seagate']['available']
        (test_root/'results').mkdir()
        alias = test_root/'results'/'seagate'
        alias.symlink_to(test_root/'missing')
        assert not project_storage(test_root)['seagate']['available']
        (test_root/'missing').mkdir()
        assert not project_storage(test_root)['seagate']['separate_from_project']
        meminfo = Path(temporary) / 'meminfo'
        meminfo.write_text('MemTotal:       100 kB\nMemAvailable: 25 kB\nSwapTotal: 10 kB\nSwapFree: 4 kB\n')
        observed = host_memory(meminfo)
        assert observed['ram_available_fraction'] == .25
        assert observed['swap_used_bytes'] == 6 * 1024
        assert memory_advisory(observed)['severity'] == 'normal'
        constrained = dict(observed, ram_available_fraction=.25, swap_total_bytes=10, swap_used_bytes=10)
        assert memory_advisory(constrained)['severity'] == 'warning'
        assert memory_advisory(dict(observed, ram_available_fraction=.09))['severity'] == 'critical'
        database = Path(temporary) / 'index.sqlite3'
        connection = sqlite3.connect(database)
        connection.execute('CREATE TABLE source (state TEXT)')
        connection.executemany('INSERT INTO source VALUES (?)', [('missing',), ('preserved_verified',)])
        connection.commit(); connection.close()
        progress = source_index_progress(database, started_epoch=10, now_epoch=110)
        assert progress['expected_models'] == 2 and progress['indexed_dispositions'] == 1
        assert progress['linear_progress_projection_advisory']['remaining_seconds_at_observed_average'] == 100


def main():
    self_test()
    recovery = ROOT / 'results/structures/full-atlas-missing-pae-recovery-20261021-v1/state.json'
    recovery_readback_index = ROOT / 'results/structures/full-atlas-missing-pae-recovery-readback-20261202-v3/source-key-index.sqlite3'
    recovery_readback_launch = ROOT / 'metadata/full_atlas_missing_pae_recovery_readback_launch_20261202_v3.json'
    readback_started_epoch = None
    if recovery_readback_launch.exists():
        launch = json.loads(recovery_readback_launch.read_text())
        if isinstance(launch.get('created'), (int, float)):
            readback_started_epoch = launch['created']
    pmsf = ROOT / 'results/phylogeny/native-taxon-PMSF-refits-20261001-v1'
    pmsf_completed = len(list(pmsf.glob('*/receipt.json')))
    repeat_audits = sorted((ROOT / 'metadata').glob('repeatmodeler_full_panel_progress_audit_*.json'))
    repeat = None
    if repeat_audits:
        payload = json.loads(repeat_audits[-1].read_text())
        repeat = dict(audit=str(repeat_audits[-1].relative_to(ROOT)), counts=payload.get('counts', {}))
    scheduler = subprocess.run(['scontrol', 'ping'], text=True, capture_output=True, check=False)
    memory = host_memory()
    final_path = ROOT / 'metadata/full_atlas_pae_final_readback_20261223_v1.json'
    final = json.loads(final_path.read_text()) if final_path.exists() else None
    qc = ROOT / 'results/structures/full-atlas-confidence-20261223-v1/progress.json'
    qc_receipt = ROOT / 'metadata/full_atlas_confidence_20261223_v1.json'
    qc_service = unit('fungal-atlas-confidence-20261223-v1.service')
    qc_status = (json.loads(qc_receipt.read_text())['status'] if qc_receipt.exists() else
                 'running' if qc_service.get('ActiveState') == 'active' else
                 'incomplete' if qc.exists() else 'not_started_or_unavailable')
    value = dict(
        status='live_pipeline_status_advisory',
        pae_recovery=(dict(stage=final['status'], expected_models=final['expected_models'],
                           failed=final['final_explicit_failures']) if final else
                      recovery_with_projection(json.loads(recovery.read_text()))
                      if recovery.exists() else dict(state='not_started_or_unavailable')),
        pae_recovery_readback=(final or source_index_progress(recovery_readback_index, readback_started_epoch)),
        atlas_confidence=dict(progress=json.loads(qc.read_text()) if qc.exists() else None,
                              status=qc_status),
        pmsf=dict(completed_receipts=pmsf_completed, expected_fits=16),
        repeatmodeler=repeat,
        scheduler=dict(returncode=scheduler.returncode, message=(scheduler.stdout + scheduler.stderr).strip()),
        host_memory=memory,
        storage=project_storage(),
        matched_edges=matched_edges(),
        branch_validation=branch_validation(),
        host_memory_advisory=memory_advisory(memory),
        services=[unit('fungal-pae-final-readback-20261223-v1.service'), qc_service] + [unit(name) for name in (
            'fungal-full-atlas-missing-pae-recovery-20261021-v1.service',
            'fungal-full-atlas-missing-pae-recovery-readback-20261021-v1.service',
            'fungal-full-atlas-missing-pae-recovery-readback-20261202-v3.service',
            'fungal-full-atlas-pae-failure-retry-20261021-v1.service',
            'fungal-full-atlas-pae-failure-retry-20261202-v2.service',
            'fungal-full-atlas-pae-failure-retry-readback-20261021-v1.service',
            'fungal-full-atlas-pae-failure-retry-readback-20261202-v2.service',
            'fungal-full-atlas-pae-recovery-lineage-20261021-v2.service',
            'fungal-repeatmodeler-recovery-submit-20261021-v1.service',
            'fungal-repeatmodeler-recovery-audit-20261021-v1.service',
            'fungal-repeatmodeler-recovery-audit-20261201-v4.service',
            'fungal-species-taxon-pmsf-resume-20261021-v1.service',
            'fungal-species-taxon-pmsf-resume-collection-20261021-v1.service',
            'fungal-species-taxon-pmsf-resume-collection-closure-20261021-v1.service')],
        scope='Read-only runtime observation. It establishes neither completed scientific stages nor biological inference.')
    print(json.dumps(value, indent=2))


if __name__ == '__main__':
    main()
