"""Regression tests for the JSON batch interface (standard library only)."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class BatchTest(unittest.TestCase):
    def run_batch(self, cases):
        with tempfile.TemporaryDirectory() as tmp:
            inputs, outputs = Path(tmp) / "inputs", Path(tmp) / "outputs"
            inputs.mkdir()
            for key, case in cases.items():
                (inputs / f"{key}.in").write_text(json.dumps(case), encoding="utf-8")

            subprocess.run(
                [sys.executable, str(Path(__file__).with_name("main.py"))],
                env={**os.environ, "MAKEFUN_INPUT_DIR": str(inputs),
                     "MAKEFUN_OUTPUT_DIR": str(outputs)},
                check=True,
            )
            results = {p.stem: json.loads(p.read_text(encoding="utf-8"))
                       for p in outputs.glob("*.out")}

        self.assertEqual(results.keys(), cases.keys())
        return results

    def test_empty_case_does_not_interrupt_later_cases(self):
        cases = {
            "01-empty": [],
            "02-short": [1.0] * 14,
            "03-steady": [1.0] * 30,
            "04-step": [1.0] * 30 + [2.0] * 30,
        }
        results = self.run_batch({
            key: {"timestamps": list(range(len(values))), "values": values}
            for key, values in cases.items()
        })
        for key in ("01-empty", "02-short"):
            self.assertEqual(results[key], {"label": "insufficient_data", "onset_time": None})
        self.assertEqual(results["03-steady"], {"label": "no_change", "onset_time": None})
        self.assertEqual(results["04-step"]["label"], "step_stable")
        self.assertAlmostEqual(results["04-step"]["onset_time"], 30, delta=1)

    def test_invalid_samples_do_not_interrupt_a_batch(self):
        ts = list(range(30))
        vs = [1.0] * 30
        invalid = {
            "short-times": {"timestamps": ts[:-1], "values": vs},
            "short-values": {"timestamps": ts, "values": vs[:-1]},
            "missing": {"timestamps": ts},
            "not-array": {"timestamps": ts, "values": None},
            "overflow": {"timestamps": [i * 1e160 for i in ts], "values": [1] * 15 + [2] * 15},
        }
        for i, value in enumerate((0, -1, True, "1", None, float("inf"), 10**400)):
            invalid[f"value-{i}"] = {"timestamps": ts, "values": [value] + vs[1:]}
        for i, time in enumerate((False, "0", None, float("nan"), 10**400)):
            invalid[f"time-{i}"] = {"timestamps": [time] + ts[1:], "values": vs}

        later = {"timestamps": ts, "values": vs}
        results = self.run_batch({**invalid, "z-valid": later})
        for name in invalid:
            with self.subTest(case=name):
                self.assertEqual(results[name], {"label": "insufficient_data", "onset_time": None})
        self.assertEqual(results["z-valid"], {"label": "no_change", "onset_time": None})


if __name__ == "__main__":
    unittest.main()
