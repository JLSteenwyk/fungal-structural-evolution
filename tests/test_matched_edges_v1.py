import sys
from pathlib import Path
import unittest
import numpy as np
import pandas as pd
import treeswift
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from matched_geometry_v1 import common_sites, contrast, measure
from matched_profiles_v1 import DT
from matched_quartets_v1 import quartets
import matched_screen_v1 as screen


class Matched(unittest.TestCase):
    def test_null_screen_and_family_effect(self):
        rng=np.random.default_rng(101)
        n=48*12
        columns="aa sites coverage min_plddt min_reliable max_mean_pae esm support min_taxon_coverage species_aa species_aa_range geometry".split()
        df=pd.DataFrame(rng.random((n,len(columns))),columns=columns)
        df["profile"]=np.repeat(np.arange(48),12)
        df["side"]=np.tile(np.arange(12),48)
        df[screen.PCS]=rng.normal(size=(n,8))
        df["geometry"]+=df.aa*.2+(df.side==4)*2
        a,stats,_=screen.estimate(df,simulate=True)
        b,_,_=screen.estimate(df.assign(geometry=df.geometry+df.profile))
        np.testing.assert_allclose(a.residual,b.residual,atol=1e-10)
        self.assertTrue((a.p_maxT>=a.p_positive).all())
        self.assertEqual(a.loc[a.score.idxmax(),"side"],4)
        self.assertLess(a.loc[a.side==4,"p_maxT"].iloc[0],.05)

    def test_quartet(self):
        tree=treeswift.read_tree_newick("((a:0.1,b:0.2)0.95:0.3,c:0.4,(d:0.5,e:1):0.1);")
        tips=dict(a=1,b=2,c=4,d=8,e=16)
        found=list(quartets(tree,tips,[3,28]))
        self.assertEqual(found[0][1],["a","b","c","d"])
        self.assertEqual(found[1][1],["c","d","a","b"])
        self.assertEqual(found[0][2].edge_length,.3)

    def test_alignment(self):
        s=["ACFGHIKL","ACDFGHIKL","ACFGHIKL","ACDFGHIKL"]
        x=common_sites(s)
        self.assertEqual(x.shape,(4,8))
        for seq,ix in zip(s,x):
            self.assertEqual("".join(seq[i] for i in ix),s[0])

    def test_contrast(self):
        # AB|CD with pendant edges 1,2,3,4 and internal edge 5.
        self.assertEqual(contrast(np.array([3,9,10,10,11,7])),5.)
        self.assertLess(contrast(np.array([1,0,0,0,0,1])),0.)

    def test_invariance_and_mask(self):
        x=np.zeros(50,dtype=DT)
        x["aa"]=ord("A")
        x["xyz"]=np.random.default_rng(2).normal(size=(50,3))
        x["p"]=90
        y=x.copy()
        y["p"][0]=40
        y["xyz"]=y["xyz"][:,[1,2,0]] + 16
        y["xyz"][0]=500
        tri=np.full(50,ord("P"),np.uint8)
        info,pairs=measure([x,x,y,y],[tri]*4)
        self.assertEqual(info["sites"],49)
        np.testing.assert_equal(pairs,np.zeros((6,4)))
        y["p"][:]=10
        self.assertEqual(measure([x,y],[tri]*2)[0]["status"],"under_30_sites")


if __name__=="__main__":
    unittest.main()
