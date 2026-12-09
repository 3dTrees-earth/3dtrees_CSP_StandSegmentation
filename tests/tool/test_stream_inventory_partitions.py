"""Local COPC scanner regression tests; no production data or services."""

from pathlib import Path
import sys
import tempfile
import unittest

import laspy
import numpy as np
from scipy.spatial import ConvexHull
import json
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow"))
from stream_inventory_partitions import decompression_groups, exact_instance_ids, process  # noqa: E402


FIXTURE = ROOT / "tests" / "tool" / "fixtures" / "multi-instance.copc.laz"


class ScannerTests(unittest.TestCase):
    def test_selected_groups_preserve_partitions_and_exact_hull(self):
        with tempfile.TemporaryDirectory() as temporary:
            outputs = []
            for selective in (False, True):
                root = Path(temporary) / str(selective)
                root.mkdir()
                config = {
                    "input": str(FIXTURE),
                    "output_dir": str(root / "partitions"),
                    "hull_path": str(root / "hull.bin"),
                    "partitions": 8,
                    "chunk_points": 5000,
                    "layouts": [
                        {"slug": "FM", "instance": "PredInstance_FM",
                         "columns": ["X", "Y", "Z", "PredInstance_FM",
                                     "species_id_FM", "species_prob_FM",
                                     "PredScore_FM", "PredSemantic_FM"]},
                        {"slug": "SAT", "instance": "PredInstance_SAT",
                         "columns": ["X", "Y", "Z", "PredInstance_SAT"]},
                    ],
                    "non_tree_ids": [0],
                    "selective_decompression": selective,
                }
                outputs.append((root, process(config)))

            baseline, selected = outputs
            self.assertEqual(selected[1]["decompressed_groups"],
                             ["XY_RETURNS_CHANNEL", "Z", "ALL_EXTRA_BYTES"])
            self.assertEqual(selected[1]["source_point_reads"], 1)
            self.assertEqual(selected[1]["selector"], "python_sequential_selective")
            self.assertNotIn("classification", selected[1]["loaded_dimensions"])
            self.assertTrue(list((baseline[0] / "partitions").glob("*/*.bin")))
            for source in (baseline[0] / "partitions").glob("*/*.bin"):
                target = selected[0] / "partitions" / source.relative_to(
                    baseline[0] / "partitions")
                self.assertEqual(source.read_bytes(), target.read_bytes())

            vertices = np.fromfile(selected[0] / "hull.bin", dtype="<f8").reshape(-1, 2)
            with laspy.open(FIXTURE) as reader:
                points = reader.read()
            full_xy = np.column_stack((points.x, points.y))
            full_hull = ConvexHull(full_xy)
            self.assertAlmostEqual(ConvexHull(vertices).volume, full_hull.volume, places=9)


class DecompressionGroupTests(unittest.TestCase):
    def test_scan_direction_and_edge_flags_survive_selective_decompression(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "flags.laz"
            header = laspy.LasHeader(point_format=6, version="1.4")
            header.scales = [0.01, 0.01, 0.01]
            cloud = laspy.LasData(header)
            count = 64
            cloud.x = np.arange(count, dtype=float)
            cloud.y = np.zeros(count)
            cloud.z = np.zeros(count)
            cloud.scan_direction_flag = np.arange(count) % 2
            cloud.edge_of_flight_line = (np.arange(count) // 2) % 2
            cloud.write(path)
            with laspy.open(path) as reader:
                selection, groups = decompression_groups(reader.header, {"X", "scan_direction_flag", "edge_of_flight_line"})
            self.assertIn("FLAGS", groups)
            with laspy.open(path, decompression_selection=selection) as reader:
                points = reader.read_points(count)
            np.testing.assert_array_equal(np.asarray(points.scan_direction_flag), np.arange(count) % 2)
            np.testing.assert_array_equal(np.asarray(points.edge_of_flight_line), (np.arange(count) // 2) % 2)


class InstanceIdTests(unittest.TestCase):
    def test_ids_must_survive_float64(self):
        np.testing.assert_array_equal(exact_instance_ids(np.array([1, 2], dtype=np.uint32), "id"), [1.0, 2.0])
        with self.assertRaisesRegex(ValueError, "exceed"):
            exact_instance_ids(np.array([2**53 + 1], dtype=np.uint64), "id")
        with self.assertRaisesRegex(ValueError, "whole numbers"):
            exact_instance_ids(np.array([1.1, 1.2]), "id")


if __name__ == "__main__":
    unittest.main()
