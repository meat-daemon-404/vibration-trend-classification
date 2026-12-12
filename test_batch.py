"""Regression tests for the JSON batch interface (standard library only)."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class BatchTest(unittest.TestCase):
    def test_empty_case_does_not_interrupt_later_cases(self):
        cases = {
            "01-empty": [],
            "02-short": [1.0] * 14,
            "03-steady": [1.0] * 30,
            "04-step": [1.0] * 30 + [2.0] * 30,
        }
        with tempfile.TemporaryDirectory() as tmp:
            inputs, outputs = Path(tmp) / "inputs", Path(tmp) / "outputs"
            inputs.mkdir()
            for key, values in cases.items():
                case = {"timestamps": list(range(len(values))), "values": values}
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
        for key in ("01-empty", "02-short"):
            self.assertEqual(results[key], {"label": "insufficient_data", "onset_time": None})
        self.assertEqual(results["03-steady"], {"label": "no_change", "onset_time": None})
        self.assertEqual(results["04-step"]["label"], "step_stable")
        self.assertAlmostEqual(results["04-step"]["onset_time"], 30, delta=1)


if __name__ == "__main__":
    unittest.main()
