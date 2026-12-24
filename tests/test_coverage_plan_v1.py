"""Compare the simultaneous projection to individual prunings using the original methods."""

import sys
import unittest
from itertools import combinations
from pathlib import Path
import pandas as pd
import treeswift

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from coverage_opportunities_v1 import BASE, incident, local_options, positive_options
from coverage_rank_v1 import prioritize
from coverage_budget_v1 import budget, category
from ortholog_local_reconciliation_v1 import local
from project_ortholog_structures_v1 import gene_splits, project
from reconcile_ortholog_panels_v1 import Hierarchy


class Coverage(unittest.TestCase):
    def test_counterfactual_projection(self):
        tips = {name: 1 << i for i, name in enumerate("abcdef")}
        edges = [3, 7, 15]
        both = set(edges) | {63 ^ s for s in edges}
        arms = {s: incident(both, s, 63) for s in edges}
        models = [Hierarchy(edges, 6, 15)]
        rooted = treeswift.read_tree_newick(
            "((((a:1,b:1):1,c:1):1,d:1):1,(e:1,f:1):1);"
        )
        for raw in [
            "(((a:1,b:1)0.9:1,c:1)1:1,d:1,(e:1,f:1)1:1);",
            "(((b:1,c:1)1:1,a:1)1:0,d:1,(e:1,f:1)1:1);",
        ]:
            tg = treeswift.read_tree_newick(raw)
            for size in range(3, 7):
                for subset in combinations(tips.values(), size):
                    observed = sum(subset)
                    opts = local_options(rooted, tips, observed, tips, models, arms)
                    actual = list(positive_options(tg, tips, observed, opts))
                    for add in [BASE] + [b for b in tips.values() if b not in subset]:
                        group = observed | (add & 63)
                        chosen = {k: v for k, v in tips.items() if v & group}
                        good = local(rooted, chosen, tips, models)
                        gene = gene_splits(tg, tips, group)
                        want = {
                            edges[i]
                            for m, i in project(edges, group).items()
                            if edges[i] in good and gene.get(m) == 2
                        }
                        self.assertEqual({s for s, m, _ in actual if m & add}, want)

    def test_rank_independent_families(self):
        frame = pd.DataFrame(
            dict(
                profile=[1, 1, 1, 2],
                near=[2, 1, 1, 0],
                repeatable=[True] * 4,
                anchored=[True] * 4,
                new_edges=[2, 1, 1, 1],
                seconds=[None, 3, 2, 2],
                scope=["long"] + ["in_range"] * 3,
                atlas_index=[1, 2, 3, 4],
                xref=[0, 0, 0, 0],
            )
        )
        result = prioritize(frame)
        self.assertEqual(result[result.chosen].atlas_index.tolist(), [3, 4])

    def test_cost_domain_and_deduplication(self):
        frame = pd.DataFrame(
            dict(
                length=[70, 70, 69, 1024, 1025, 90],
                canonical=[1] * 5 + [0],
                digest=list("aabcde"),
            )
        )
        self.assertEqual(
            list(category(frame)),
            ["in_range", "in_range", "short", "in_range", "long", "noncanonical"],
        )
        table = pd.DataFrame(
            dict(fast=[1, 2], median=[3600, 7200], slow=[7200, 7500], bytes=[10, 20]),
            index=[1, 15],
        )
        self.assertEqual(budget(frame.iloc[[0, 1, 3]], table)["gpu_hours"]["median"], 3)
        with self.assertRaises(ValueError):
            budget(frame, table)


if __name__ == "__main__":
    unittest.main()
