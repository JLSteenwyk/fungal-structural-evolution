"""Offline controls for retry membership and directional source QC."""
from collections import Counter
import gzip
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from atlas_confidence_v1 import describe
from check_atlas_confidence_shards_v1 import validate
from close_atlas_pae_retries_v1 import checked_rows, publish
from summarize_fungal_splits_v1 import fungal_side


class ConfidenceTests(unittest.TestCase):
    def test_confidence_output_checks(self):
        metrics = describe(np.zeros((3, 3)), np.array([90., 70., 45.]), np.ones((3, 3)))
        row = dict(metrics, model_id="test", version=1, sequence_sha256="a"*64,
                   prediction_config_sha256="", source="AFDB", pae_origin="original", pae_sha256="b"*64)
        profile = dict(row, length=3)
        validate(row, profile)
        for change in (dict(model_id="other"), dict(both_ge70_pairs=3), dict(pae_le20=5),
                       dict(both_ge70_pae_le5=3), dict(mean_pae=float("nan")), dict(pae_origin="local")):
            with self.assertRaises(ValueError):
                validate(dict(row, **change), profile)

    def test_split_orientation_excludes_role_boundary(self):
        taxa = {"A", "B", "C", "D", "O1", "O2"}
        fungi = {"A", "B", "C", "D"}
        for side in ({"A", "B"}, taxa - {"A", "B"}):
            self.assertEqual(fungal_side(side, taxa, fungi), ["A", "B"])
        self.assertIsNone(fungal_side(fungi, taxa, fungi))
        self.assertIsNone(fungal_side({"O1", "A"}, taxa, fungi))
        self.assertIsNone(fungal_side({"O1", "O2"}, taxa, fungi))

    def test_mask_direction_and_diagonal(self):
        pae = np.array([[0., 4, 5], [15, 0, 10], [20, 30, 0]])
        scores = np.array([70., 90., 49.])
        xyz = np.array([[-1., 0, 0], [0., 0, 0], [1., 0, 0]])
        result = describe(pae, scores, xyz)
        self.assertEqual(result["off_diagonal"], 6)
        self.assertEqual([result[f"pae_le{t}"] for t in (5, 10, 20)], [2, 3, 5])
        self.assertEqual(result["both_ge70_pairs"], 2)
        self.assertEqual([result[f"both_ge70_pae_le{t}"] for t in (5, 10, 20)], [1, 1, 2])
        self.assertAlmostEqual(result["ca_radius_gyration_angstrom"], (2/3)**.5)
        self.assertEqual(result, describe(pae, scores, xyz + 20))

    def test_zero_eligible_pairs(self):
        result = describe(np.zeros((1, 1)), np.array([49]), np.zeros((1, 3)))
        self.assertEqual(result["both_ge70_pairs"], 0)
        self.assertEqual(result["pae_le20"], 0)

    def test_retry_targets(self):
        with tempfile.TemporaryDirectory() as root, sqlite3.connect(":memory:") as db:
            path = Path(root) / "manifest.gz"
            model = dict(model_id="A", version=6, length=2)
            db.execute("CREATE TABLE source (k TEXT PRIMARY KEY, model TEXT, state TEXT)")
            db.execute("INSERT INTO source VALUES (?,?,?)", ("A-v6", json.dumps(model), "recovery_failed"))

            def apply(row, before, after):
                with gzip.open(path, "wt") as f:
                    f.write(json.dumps(row) + "\n")
                return list(checked_rows(db, path, before, after, Counter(), Counter()))

            failure = dict(model=model, status="retrieval_failed", error_type="HTTPError")
            success = dict(model=model, status="retrieval_verified")
            with self.assertRaises(ValueError):
                apply(dict(success, model=dict(model, length=3)), "recovery_failed", "closure_retry_verified")
            self.assertFalse(apply(failure, "recovery_failed", "closure_retry_verified"))
            with self.assertRaises(ValueError):
                apply(failure, "awaiting_paced", "paced_verified")
            self.assertEqual(apply(success, "awaiting_paced", "paced_verified"), [success])
            with self.assertRaises(ValueError):
                apply(success, "awaiting_paced", "paced_verified")

    def test_immutable_receipt(self):
        with tempfile.TemporaryDirectory() as root:
            dest = Path(root) / "proof.json"
            publish(dest, {"count": 3})
            with self.assertRaises(FileExistsError):
                publish(dest, {"count": 4})
            self.assertEqual(json.loads(dest.read_text()), {"count": 3})


if __name__ == "__main__":
    unittest.main()
