"""Small offline invariants for full-cohort orthology and structure joins."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from count_ortholog_structure_pairs_v1 import build, FIELDS
from ortholog_family_coverage_v1 import candidates
from project_ortholog_structures_v1 import project, gene_splits, treeswift
from reconcile_ortholog_panels_v1 import Hierarchy, reconcile
from ortholog_local_reconciliation_v1 import local


def pair(a,b):
    return "".join(f"{a:06x}{b:06x}{i}\n" for i in (0,1))


class Joins(unittest.TestCase):
    def test_local_does_not_propagate_distant_conflict(self):
        bits={s:1<<i for i,s in enumerate("ABCDEF")}
        h=Hierarchy([3,7,24],6,7)
        t=treeswift.read_tree_newick("(((A:1,B:1):1,C:1):1,((D:1,F:1):1,E:1):1);")
        self.assertIn(3,local(t,bits,bits,[h]))
        self.assertNotIn(24,local(t,bits,bits,[h]))
        alt=Hierarchy([5,7,24],6,7)
        self.assertNotIn(3,local(t,bits,bits,[h,alt]))
        missing={k:v for k,v in bits.items() if k!="C"}
        self.assertNotIn(3,local(t,missing,bits,[h]))

    def test_rooted_reconciliation(self):
        h=Hierarchy([3,7],5,7)
        bits={s:1<<i for i,s in enumerate("ABCDE")}
        for nwk,expect in [("(((A,B),C),(D,E));",0), ("(((A,C),B),(D,E));",1)]:
            t=treeswift.read_tree_newick(nwk)
            self.assertEqual(reconcile(t,set(bits),bits,[h]),(5,[[expect,expect]],0,0,0))
        u=treeswift.read_tree_newick("((A,B,C),(D,E));")
        self.assertEqual(reconcile(u,set(bits),bits,[h]),(5,[[0,0]],1,1,0))
        with self.assertRaises(ValueError):
            Hierarchy([3,12],5,7)

    def test_missing_taxon_collapses_path(self):
        # AB|CDE and ABC|DE become the same path when C is unobserved.
        self.assertEqual(project([3,7],31),{28:0,24:1})
        self.assertEqual(project([3,7],27),{})
        self.assertEqual(project([28,24],31),project([3,7],31))
        self.assertEqual(project([3,7],15),{12:0})
        self.assertEqual(project([3,7],7),{})

    def test_gene_path_and_zero(self):
        tree=treeswift.read_tree_newick("((A:1,B:1):0,C:1,(D:1,E:1):2);")
        tips={name:1<<i for i,name in enumerate("ABCDE")}
        self.assertEqual(gene_splits(tree,tips,31),{28:1,24:2})
        self.assertEqual(gene_splits(tree,tips,27),{24:0})
        with self.assertRaises(ValueError):
            gene_splits(tree,tips,63)

    def test_candidates(self):
        data = np.zeros((9,8), dtype=np.uint32)
        data[:,1] = [0]*3+[1]*4+[2]*2
        data[:,4:6] = 1
        data[5:7,4] = 0
        data[7:,5] = 0
        degree = np.array([2,2,2,1,1,0,0,1,1])
        self.assertEqual(candidates(data,degree).tolist(), [2,2,2,1,1,0,0,0,0])
        degree[:3] = [1,2,1]
        self.assertEqual(candidates(data,degree)[:3].tolist(), [0,1,0])
        degree[0] = 3
        with self.assertRaises(ValueError):
            candidates(data,degree)

    def test_stream(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            exe = build(root)
            data = np.zeros((5,8), dtype="<u4")
            data[:,0] = [0,1,2,3,3]
            data[:,3] = [3,1,2,0,1]
            data[:,4] = [1,1,1,0,0]
            data.tofile(root/"proteins")
            np.array([1,1,2,3,4], dtype="<u4").tofile(root/"seq")
            one, two = root/"one", root/"two"
            common = pair(0,1)+pair(0,2)+pair(1,2)+pair(1,3)+pair(1,4)
            one.write_text(common+pair(2,3))
            two.write_text(common+pair(2,4))
            cmd = [exe, root/"proteins", root/"seq", one,two,"5","1","1",root/"x"]
            self.assertEqual(subprocess.check_output(cmd,text=True).strip(),"6 6 5")
            self.assertEqual(np.fromfile(root/"xprofile.u64",dtype="<u8").tolist(),
                             [6,5,4,2,1,1,3,3,1,1,1])
            self.assertEqual(np.fromfile(root/"xdegree.u32",dtype="<u4").tolist(),[2,2,2,0,0])
            for suffix in (pair(3,4),pair(0,1),pair(3,6),pair(2,3)[:14]):
                one.write_text(common+suffix)
                self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode,0)


if __name__ == "__main__":
    unittest.main()
