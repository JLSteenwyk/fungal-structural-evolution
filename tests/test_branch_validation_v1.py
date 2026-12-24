"""Small exact checks for the alternative tip, tree, confidence and fit calculations."""
import sys
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
import treeswift

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from branch_alternate_tips_v1 import alternate
from branch_root_audit_v1 import audit_one
from branch_local_masks_v1 import geom
from branch_pooled_tips_v1 import within_between
from matched_quartets_v1 import quartets
from matched_screen_v1 import estimate,PCS


class Validation(unittest.TestCase):
    def test_change_only_available_arms(self):
        tree=treeswift.read_tree_newick("((a:0.1,b:0.2):0.3,c:0.4,(d:0.5,e:1):0.1);")
        tips=dict(a=1,b=2,c=4,d=8,e=16)
        q=list(alternate(tree,tips,[3,28]))
        self.assertEqual(q[0][2:],(["a","b","c","d"],["a","b","c","e"]))
        self.assertEqual(q[1][2:],(["c","d","a","b"],["c","e","a","b"]))

    def test_rounding_does_not_change_original_child_winner(self):
        tree=treeswift.read_tree_newick("((a:1,b:2):3,c:4,((e:0.1,d:0.10000000000000002):1,f:4):1);")
        tips=dict(a=1,b=2,c=4,d=8,e=16,f=32)
        old=next(quartets(tree,tips,[3]))[1]
        _,_,first,second=next(alternate(tree,tips,[3]))
        self.assertEqual(first,old)
        self.assertEqual(first[-1],"e")
        self.assertEqual(second[-1],"d")

    def test_reroot_preserves_topology_and_distances(self):
        tree=treeswift.read_tree_newick("((a:0.2,b:0.3):0.4,(c:0.1,(d:0.4,e:3.0):0.15):0.7);")
        self.assertEqual(audit_one(tree),7)

    def test_signed_distance_change(self):
        d=np.array([[1,2],[1,2],[6,7],[6,7]],float)
        self.assertEqual(geom(d),1.)
        self.assertEqual(geom(d[[0,2,1,3]]),-.5)

    def test_inclusive_model_matches_centered_slope_and_counts(self):
        rng=np.random.default_rng(3071)
        fields="aa sites coverage min_plddt min_reliable max_mean_pae esm support min_taxon_coverage species_aa species_aa_range geometry".split()
        x=pd.DataFrame(rng.random((400,len(fields))),columns=fields)
        x["profile"]=np.repeat(np.arange(50),8)
        x["side"]=np.tile(np.arange(8),50)
        x[PCS]=rng.normal(size=(len(x),len(PCS)))
        a,report,_=estimate(x)
        b,slope=within_between(x)
        self.assertAlmostEqual(slope,report["slope"],places=9)
        self.assertEqual(a.n.sum(),b.n.sum())
        more,_=within_between(pd.concat([x,x.iloc[:1].assign(profile=999)]))
        self.assertEqual(more.n.sum(),len(x)+1)


if __name__=="__main__":
    unittest.main()
