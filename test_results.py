"""Check the paper's main claims directly from the public CSVs, without downloads."""
import csv
import math
from pathlib import Path
from statistics import mean
import unittest


def rows(name):
    with (Path(__file__).parent / name).open() as source:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(source)]


class Results(unittest.TestCase):
    def test_native_depth_and_recovery(self):
        controls = rows("paper/controls.csv")
        self.assertEqual(len(controls), 33)
        event, = [r for r in controls if r["offset_windows"] == 0]
        self.assertEqual(event["core_count"], 82)
        self.assertAlmostEqual(event["loss_pct"], 1.90024, places=5)
        box, = [r for r in rows("pixel/depths.csv") if r["center_h"] == 0]
        self.assertAlmostEqual(box["box"] / 10000, 0.0366, places=4)
        self.assertAlmostEqual((box["box_injected"] - box["box"]) / 10000, 1.8783, places=4)

    def test_track_and_figure(self):
        frames = rows("paper/series.csv")
        self.assertEqual(len(frames), 97)
        visible = [r for r in frames if r["on_detector"]]
        self.assertEqual(len(visible), 64)
        self.assertEqual(sum(r["row"] > 2048.5 for r in visible), 62)
        for r in visible:
            self.assertLess(math.hypot(r["peak_col"]-r["col"], r["peak_row"]-r["row"]), .70)
        core = [r for r in frames if abs(r["hours"]) < 1.368]
        self.assertEqual(len(core), 16)
        for k, expected in [("loss_pct", 1.9272), ("raw_pct", 2.0150), ("peer_pct", 1.9385)]:
            self.assertAlmostEqual(mean(r[k] for r in core), expected, places=4)
        for r in frames:
            self.assertAlmostEqual(r["loss_pct"] - r["raw_pct"], r["residual_pct"])

    def test_correction_moves_between_columns(self):
        data = rows("paper/collateral.csv")
        self.assertEqual(len(data), 480)
        for center, expected in [(-1, -1.90), (1, 1.86)]:
            values = [r["correction_1405"] - r["correction_1406"]
                      for r in data if abs(r["hours"] - center) < .5]
            self.assertEqual(len(values), 30)
            self.assertAlmostEqual(mean(values), expected, places=2)
