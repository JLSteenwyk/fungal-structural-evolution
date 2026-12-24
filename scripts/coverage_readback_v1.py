"""Replay tip choice and unique species splits for planned additions. No coordinates used."""

from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import treeswift
from branch_alternate_tips_v1 import alternate
from project_ortholog_structures_v1 import project, orient
from coverage_plan_v1 import OUT, ORTH, IX, PANEL, stage, read, require, verify
from coverage_rank_v1 import SEQ, AXES, MANIFEST
from coverage_budget_v1 import budget
from matched_comparisons_v1 import TREES


def main():
    rc = OUT / "rank.json"
    finish = stage(
        "readback",
        [
            rc,
            Path("scripts/branch_alternate_tips_v1.py"),
            Path("scripts/project_ortholog_structures_v1.py"),
            Path("scripts/coverage_budget_v1.py"),
            Path("scripts/coverage_rank_v1.py"),
            ORTH / "index.json",
        ],
    )
    verify(read(rc)["outputs"])
    verify(read(rc)["inputs"])
    verify(read(OUT / "opportunities.json")["outputs"])
    verify(read(OUT / "opportunities.json")["inputs"])
    c = pd.read_table(OUT / "targets.tsv.gz")
    c = c[c.chosen].copy()
    branches = pd.read_table(OUT / "branches.tsv")
    near = set(branches.loc[branches.current.between(10, 19), "side"])
    bins = pd.read_table(OUT / "timing-bins.tsv", index_col="bin")
    axes = read(AXES)
    views = [
        [int(b["split_mask_hex"], 16) for b in v["branches"]]
        for v in axes["views"]
        if v["cohort"] == "full_primary"
    ]
    a = np.fromfile(IX, dtype="<u4").reshape(-1, 8)
    core = np.fromfile(PANEL, dtype="u1") > 0
    seq = np.fromfile(SEQ, dtype="<u4")
    names = read(ORTH / "index.json")["species"]
    bit = {int(i): 1 << axes["positions"][t] for i, t in names.items()}
    selected = set(c.atlas_index)
    tips = defaultdict(dict)
    digests = defaultdict(dict)
    for i in np.flatnonzero(
        core
        & np.isin(a[:, 1], c.profile)
        & ((a[:, 3] > 0) | np.isin(a[:, 6], c.atlas_index))
    ):
        s, f, _, state, _, _, idx, num = map(int, a[i])
        key = f"{s}_{num}"
        tips[f][key] = bit[s]
        digests[f][key] = seq[i]
    manifests = (
        pd.read_table(MANIFEST, usecols=["relative_path", "sha256"])
        .set_index("relative_path")
        .sha256.to_dict()
    )
    options = defaultdict(dict)
    for chunk in pd.read_table(OUT / "projected.tsv.gz", chunksize=200000):
        for r in chunk[
            chunk.atlas_index.isin(selected) & (chunk.support >= 0.9)
        ].itertuples():
            options[r.profile][int(r.side, 16)] = (r.support, 1 - r.existing)
    rows = []
    for r in c.itertuples():
        f = r.profile
        parts = options[f]
        require(len(parts) == r.supported and len(tips[f]) == r.modeled + 1, f)
        group = sum(tips[f].values())
        for edges in views:
            valid = project(edges, group)
            require(
                all(
                    orient(s & group, group) in valid
                    and edges[valid[orient(s & group, group)]]
                    in (s, s ^ ((1 << 526) - 1))
                    for s in parts
                ),
                f,
            )
        rel = f"Source/WorkingDirectory/Trees_ids/OG{f:07d}.txt"
        verify({TREES / rel: manifests[rel]})
        tree = treeswift.read_tree_newick((TREES / rel).read_text().strip())
        for side, node, primary, backup in alternate(tree, tips[f], parts):
            support, new = parts[side]
            require(abs(float(node.label) - support) < 1e-9, "Support")
            unique = any(
                len({digests[f][name] for name in q}) == 4 for q in [primary, backup]
            )
            rows.append(
                (f, hex(side), new, unique, ",".join(primary), ",".join(backup))
            )
    d = pd.DataFrame(
        rows, columns=["profile", "side", "new", "distinct", "primary", "backup"]
    )
    d["multiple"] = d.groupby("profile").distinct.transform("sum") >= 2
    gains = d[(d.new == 1) & d.distinct]
    focal = gains[gains.multiple & gains.side.isin(near)]
    c["postcheck"] = np.select(
        [
            c.profile.isin(focal.profile),
            c.profile.isin(gains[gains.multiple].profile),
            c.profile.isin(gains.profile),
        ],
        [1, 2, 3],
        default=4,
    )
    priority = c[c.postcheck == 1]
    additional = gains[gains.profile.isin(priority.profile)]
    branches["postcheck_new"] = (
        branches.side.map(additional.groupby("side").size()).fillna(0).astype(int)
    )
    branches["postcheck_total"] = branches.current + branches.postcheck_new
    paths = [OUT / "quartets.tsv.gz", OUT / "checked.tsv", OUT / "coverage.tsv"]
    for path, frame in zip(paths, [d, c, branches]):
        frame.to_csv(path, sep="\t", index=False)
    summaries = {}
    for k in [1, 2, 3]:
        g = c[c.postcheck <= k]
        summaries[str(k)] = dict(
            families=len(g),
            taxa=g.taxon_id.nunique(),
            new_edges=int(gains.profile.isin(g.profile).sum()),
            fourth=int((g.modeled == 3).sum()),
            fifth=int((g.modeled == 4).sum()),
            accession=g.accessions.notna().sum().item(),
            xref=int(g.xref.sum()),
            **budget(g, bins),
        )
    finish(
        paths,
        panels=summaries,
        quartets=len(d),
        near_helped=focal.side.nunique(),
        could_cross=int(
            ((branches.current < 20) & (branches.postcheck_total >= 20)).sum()
        ),
        near_cross=int(
            (branches.side.isin(near) & (branches.postcheck_total >= 20)).sum()
        ),
    )


if __name__ == "__main__":
    main()
