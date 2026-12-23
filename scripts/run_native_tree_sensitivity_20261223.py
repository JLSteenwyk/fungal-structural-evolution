#!/usr/bin/env python3
"""Execute the frozen 560 comparisons against the resumed 16-fit collection."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import psutil
from run_ortholog_pair_guide_comparison import sha

TEMPLATE = Path("metadata/native_subset_tree_comparison_plan_20261002.json")
COLLECTION = Path("metadata/species_taxon_pmsf_resume_collection_completed_20261021_v1.json")
HISTORIC = Path("scripts/record_completed_process_handoffs_v2.py")
TAG = "20261223-v1"
BASE = Path("results/phylogeny") / ("native-tree-sensitivity-" + TAG)
WORK = BASE / "replay"
PLAN = BASE / "plan.json"
OUTPUT = BASE / "comparisons"
FINAL = Path("metadata/native_subset_tree_comparisons_completed_20261223_v1.json")


def save(path, value):
    with path.open("x") as handle:
        json.dump(value, handle, indent=2)
        handle.write("\n")


def prepare():
    if psutil.virtual_memory().available < 16 * 2**30 or shutil.disk_usage(".").free < 100 * 2**30:
        raise RuntimeError("Insufficient resources for native subset comparisons")
    plan = json.loads(TEMPLATE.read_text())
    if sha(COLLECTION) != "03f971bfd9fedb7e86701f36ed99b00b06f0f805ad3902dde2e83f1bba7a6b46":
        raise ValueError("Resumed PMSF receipt changed")
    WORK.mkdir(parents=True)
    snapshot = subprocess.check_output(["git", "archive", "1931c56e", str(HISTORIC)])
    subprocess.run(["tar", "-x", "-C", str(WORK)], input=snapshot, check=True)
    for folder in ["config", "metadata", "results", "data"]:
        (WORK / folder).symlink_to(Path(folder).resolve(), target_is_directory=True)
    for script in Path("scripts").glob("*.py"):
        if script != HISTORIC:
            (WORK / script).symlink_to(script.resolve())
    plan.update(native_completion=str(COLLECTION), output=str(OUTPUT))
    plan["pins"].update({str(p): sha(p) for p in (COLLECTION, TEMPLATE, Path(__file__))})
    for path, digest in plan["pins"].items():
        if sha(WORK / path) != digest:
            raise ValueError("Changed input " + path)
    plan["preflight"] = dict(available_ram=psutil.virtual_memory().available,
                             free_disk=shutil.disk_usage(".").free, historical_helper_commit="1931c56e")
    save(PLAN, plan)


def launch(label, script, *args):
    unit = f"fungal-native-trees-{label}-{TAG}.service"
    wait_plan = BASE / (label + "-plan.json")
    launch_path = BASE / (label + "-launch.json")
    save(wait_plan, dict(dependencies=[], command=[sys.executable, "scripts/" + script, *map(str, args)],
                         pins={str(PLAN): sha(PLAN), **json.loads(PLAN.read_text())["pins"]}))
    cmd = [sys.executable, "scripts/run_after_verified_dependencies_v2.py", "--plan", str(wait_plan)]
    run = ["systemd-run", "--user", "--wait", "--collect", "--unit=" + unit,
           "--working-directory=" + str(WORK.resolve()), "--property=CPUQuota=200%",
           "--property=MemoryMax=16G", "--property=MemorySwapMax=0", "--property=Nice=10",
           "--setenv=OPENBLAS_NUM_THREADS=1", "--setenv=OMP_NUM_THREADS=1", "--setenv=PYTHONUNBUFFERED=1", *cmd]
    proc = subprocess.Popen(run)
    for _ in range(100):
        if proc.poll() is not None:
            break
        pid = subprocess.check_output(["systemctl", "--user", "show", unit, "-p", "MainPID", "--value"],
                                      text=True).strip()
        if pid.isdigit() and int(pid):
            process = psutil.Process(int(pid))
            if process.cmdline() == cmd:
                save(launch_path, dict(unit=unit, pid=int(pid), created=process.create_time(),
                     cmdline=cmd, plan=str(wait_plan), plan_sha256=sha(wait_plan), systemd_launch_command=run))
                break
        time.sleep(.1)
    if proc.wait() or not launch_path.exists():
        raise RuntimeError("Check journal for " + unit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if not args.resume:
        prepare()
    if not (OUTPUT / "receipt.json").exists():
        launch("compare", "compare_native_subset_tree_views.py", "--plan", PLAN)
    if not (OUTPUT / "readback.json").exists():
        launch("readback", "readback_native_subset_tree_views.py", "--plan", PLAN, "--output", OUTPUT / "readback.json")
    launches = [str(BASE / (s + "-launch.json")) for s in ("compare", "readback")]
    completion = BASE / "completion-plan.json"
    if not completion.exists():
        save(completion, dict(source_plan=str(PLAN), output=str(FINAL), launches=launches,
             pins={p: sha(p) for p in launches}, scope=json.loads(PLAN.read_text())["scope"]))
    if not FINAL.exists():
        subprocess.run([sys.executable, "scripts/close_native_subset_tree_views.py", "--plan", str(completion)],
                       cwd=WORK, check=True)


if __name__ == "__main__":
    main()
