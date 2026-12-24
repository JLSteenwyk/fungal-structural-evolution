# Working on fungal structural evolution

The project owner selected Seagate for the remainder of the project on
23 December 2026. Use it for new analysis outputs, large downloads, caches,
scratch, checkpoints and job logs. Keep versioned code, tests, configuration,
small summaries and documentation in this repository.

- Work from the repository root. Read [the tracker](docs/project-tracker.md)
  and [the Seagate runbook](docs/matched-edges-v1.md) before resuming.
  The [candidate validation](docs/branch-validation-v1.md) supersedes
  interpretation of the initial five flags. Use its corrected tip batch
  directory and keep the original panel and expanded panels separate.
  For new structures use the [coverage plan](docs/coverage-plan-v1.md)
  and its checked `plan.tsv`. Six AFDB downloads are already staged on
  Seagate outside the frozen atlas. Verify the receipts before resuming.
  Run `python3 scripts/seagate_project.py` to validate the device and
  `python3 scripts/report_live_pipeline_status_v1.py` for live progress.
- On bizon use `results/seagate/<analysis>/<version>` with an explicit
  output path. Set temporary directories and tool-specific caches under the
  same drive. Import `storage()` from `scripts/seagate_project.py` or run the
  preflight at launch. Do not silently fall back to NVMe when the mount is absent.
  Older scripts can have hardcoded paths. Check those before new runs.
- Keep existing input paths, archived links and ongoing jobs intact. The
  RepeatModeler recovery array and older data remain at their existing locations.
  Inspect Slurm, user services and host memory before starting more work.
- Record the exact command, input hashes, software versions, stage disposition,
  output hashes and restart point. Update the tracker and the relevant runbook.
  Use a new version for changed analysis definitions. Verify existing receipts
  and avoid running a duplicate job. Never infer success from a partial file.
- Keep bulk files out of Git. Stage only intentional files. Preserve unrelated
  changes, especially the retrieval queue snapshot. Document any missing
  dependencies and distinguish exploratory estimates from validated findings.
