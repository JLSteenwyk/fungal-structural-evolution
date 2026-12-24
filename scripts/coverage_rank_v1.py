"""Rank independent one-tip additions by branch representation, blind to divergence."""

from pathlib import Path
import numpy as np
import pandas as pd
from coverage_plan_v1 import (
    OUT,
    V,
    LINKS,
    IX,
    FAM,
    PANEL,
    ORTH,
    stage,
    read,
    verify,
    require,
)
from coverage_budget_v1 import budget, category
from matched_screen_v1 import BR, AXES, LABELS
from matched_comparisons_v1 import MANIFEST

OTHER = MANIFEST.parent.parent / "mafft" / MANIFEST.name
SEQ = ORTH / "sequence.u32"


def raw_trees(path):
    tab = pd.read_table(path, usecols=["relative_path", "sha256"])
    return {
        int(p[-11:-4]): h
        for p, h in zip(tab.relative_path, tab.sha256)
        if p.startswith("Source/WorkingDirectory/Trees_ids/OG")
    }


def check_families():
    a = np.fromfile(IX, dtype="<u4").reshape(-1, 8)
    core = np.fromfile(PANEL, dtype="u1") > 0
    known = core & (a[:, 3] > 0)
    seq = np.fromfile(SEQ, dtype="<u4")
    counts = np.bincount(a[known, 1], minlength=658183)
    size = np.bincount(a[core, 1], minlength=658183)
    mask = core & (counts[a[:, 1]] >= 3) & (size[a[:, 1]] >= 4)
    ids = dict(a[mask][:, 1:3])
    tree, other = map(raw_trees, (MANIFEST, OTHER))
    require(
        len(ids) == 21149 and all(tree[i] == other[j] for i, j in ids.items()),
        "Raw tree guide agreement",
    )
    distinct = (
        pd.DataFrame(dict(profile=a[known, 1], seq=seq[known]))
        .groupby("profile")
        .seq.nunique()
    )
    return distinct, dict(zip(a[mask & ~known, 6], a[mask & ~known, 1]))


def lookup(ids):
    records = []
    with LINKS.open("rb") as f:
        next(f)
        for i, line in enumerate(f):
            if i not in ids:
                continue
            tax, prot, digest, n, status, _ = line.decode().split("\t", 5)
            require(status == "neither", i)
            records.append((i, tax, prot, digest, int(n)))
    require(len(records) == len(ids), "Target linkage")
    return pd.DataFrame(
        records, columns=["atlas_index", "taxon_id", "protein_id", "digest", "length"]
    )


def evidence():
    # Use only previous eligibility and family counts, never effect sizes or p-values.
    current = pd.read_table(
        V / "extended.tsv", usecols=["profile", "side", "within_fit"]
    )
    branches = pd.read_table(LABELS, usecols=["fungal_taxon_ids", "fungi"])
    pos = read(AXES)["positions"]
    branches["side"] = [
        hex(sum(1 << pos[t] for t in s.split(","))) for s in branches.fungal_taxon_ids
    ]
    n = current[current.within_fit].groupby("side").size()
    pooled = (
        pd.read_table(V / "pooled.tsv", usecols=["side", "n_within"])
        .set_index("side")
        .n_within
    )
    require(
        n.to_dict() == pooled.dropna().to_dict() and len(current) == 21319,
        "Panel counts",
    )
    branches["current"] = branches.side.map(n).fillna(0).astype(int)
    require(branches.current.between(10, 19).sum() == 51, "Branch census")
    return current, branches


def prioritize(c):
    """Keep alternatives but use at most one addition per family for panel budgets."""
    c = c.copy()
    c["tier"] = np.select(
        [c.repeatable & (c.near > 0), c.repeatable], [1, 2], default=3
    )
    c = c.sort_values(
        ["tier", "near", "anchored", "new_edges", "xref", "seconds", "atlas_index"],
        ascending=[True, False, False, False, False, True, True],
    )
    c["chosen"] = (c.scope == "in_range") & ~c[
        c.scope == "in_range"
    ].profile.duplicated().reindex(c.index, fill_value=True)
    return c


def main():
    previous = [
        V / "pooled.json",
        V / "validation.json",
        OUT / "inventory.json",
        OUT / "opportunities.json",
        OUT / "budget.json",
    ]
    finish = stage(
        "rank", [*previous, Path("scripts/coverage_budget_v1.py"), SEQ, OTHER]
    )
    for rc in previous:
        verify(read(rc)["outputs"])
    for rc in previous[2:]:
        verify(read(rc)["inputs"])
    verify({OTHER: read(BR)["pins"][str(OTHER)], SEQ: read(FAM)["pins"][str(SEQ)]})
    distinct, mapping = check_families()
    current, branches = evidence()
    bins = pd.read_table(OUT / "timing-bins.tsv", index_col="bin")
    p = pd.read_table(OUT / "projected.tsv.gz")
    require(not p.duplicated(["atlas_index", "side"]).any(), "Duplicated opportunity")
    p = p[(p.support >= 0.90) & (p.profile.map(distinct) >= 3)].copy()
    require((p.profile == p.atlas_index.map(mapping)).all(), "Incorrect family")
    p["new"] = p.existing == 0
    p = p[p.groupby("atlas_index").new.transform("any")].copy()
    p = p.merge(current, on=["profile", "side"], how="left", validate="m:1")
    require(not (p.new & p.within_fit.notna()).any(), "Baseline overlap")
    p["anchor"] = p.within_fit.notna()
    near = branches.loc[branches.current.between(10, 19), "side"]
    p["close"] = p.new & p.side.isin(near)
    c = (
        p.groupby("atlas_index")
        .agg(
            profile=("profile", "first"),
            modeled=("modeled", "first"),
            core=("core", "first"),
            supported=("side", "size"),
            new_edges=("new", "sum"),
            anchors=("anchor", "sum"),
            near=("close", "sum"),
        )
        .reset_index()
    )
    c["repeatable"] = c.supported >= 2
    c["anchored"] = c.anchors > 0
    c = c.merge(lookup(set(c.atlas_index)), validate="1:1", on="atlas_index")
    missing = pd.read_table(OUT / "missing.tsv.gz")
    c = c.merge(missing, on=["digest", "length"], validate="m:1", how="left")
    require(c.canonical.notna().all(), "Unmatched targets")
    refs = pd.read_table(OUT / "accessions.tsv")
    refs = (
        refs[refs.digest.isin(c.digest)]
        .groupby("digest")
        .agg(accessions=("accession", ",".join), xref=("xref", "max"))
    )
    c = c.join(refs, on="digest")
    c["xref"] = c.xref.fillna(0).astype(int)
    c["scope"] = category(c)
    c["seconds"] = (
        ((c.length - 1) // 64).map(bins["median"]).where(c.scope == "in_range")
    )
    c = prioritize(c)
    chosen = c[c.chosen]
    require(chosen.profile.is_unique and not chosen.empty, "Target census")
    summaries = {}
    for name, g in [
        ("priority", chosen[chosen.tier == 1]),
        ("repeat", chosen[chosen.tier <= 2]),
        ("broad", chosen),
    ]:
        new = p[p.new & p.atlas_index.isin(g.atlas_index)]
        require(not new.duplicated(["profile", "side"]).any(), "Non-independent gains")
        summaries[name] = dict(
            families=len(g),
            taxa=g.taxon_id.nunique(),
            new_edges=len(new),
            fourth=int((g.modeled == 3).sum()),
            fifth=int((g.modeled == 4).sum()),
            anchored=int(g.anchored.sum()),
            accession=g.loc[g.accessions.notna(), "digest"].nunique(),
            xref=g.loc[g.xref == 1, "digest"].nunique(),
            **budget(g, bins),
        )
        if name == "priority":
            branches["potential_new"] = (
                branches.side.map(new.groupby("side").size()).fillna(0).astype(int)
            )
            branches["optimistic_total"] = branches.current + branches.potential_new
            summaries[name].update(
                near_helped=int(
                    ((branches.potential_new > 0) & branches.side.isin(near)).sum()
                ),
                could_cross=int(
                    ((branches.current < 20) & (branches.optimistic_total >= 20)).sum()
                ),
            )
    files = [
        OUT / "targets.tsv.gz",
        OUT / "priority.tsv",
        OUT / "branches.tsv",
        OUT / "gains.tsv.gz",
    ]
    for df, path in zip([c, chosen[chosen.tier == 1], branches, p[p.new]], files):
        df.to_csv(path, sep="\t", index=False)
    finish(
        files,
        alternatives=len(c),
        unique=c.digest.nunique(),
        outside_range=int((c.scope != "in_range").sum()),
        guide_tree_hash_pairs=21149,
        panels=summaries,
    )


if __name__ == "__main__":
    main()
