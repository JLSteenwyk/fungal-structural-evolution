#!/usr/bin/env python3
"""Launch cache-reconciled PAE recovery with absolute cache paths."""
from pathlib import Path
import launch_checkpoint_missing_pae_recovery_v2 as launch

launch.TAG='20261219-v3'
launch.UNIT=f'fungal-full-atlas-checkpoint-missing-pae-recovery-{launch.TAG}.service'
launch.OUTPUT=Path(f'results/structures/full-atlas-checkpoint-missing-pae-recovery-{launch.TAG}')
launch.RECEIPT=Path(f'metadata/full_atlas_checkpoint_missing_pae_recovery_{launch.TAG.replace("-", "_")}.json')
launch.LAUNCH=Path(f'metadata/full_atlas_checkpoint_missing_pae_recovery_launch_{launch.TAG.replace("-", "_")}.json')

if __name__ == '__main__': launch.main()
