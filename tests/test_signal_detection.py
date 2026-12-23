"""Unit tests for Phase 3 Biostatistics Signal Detection Engine."""

from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from src.load_db import load_into_sqlite
from src.signal_detection import (
    apply_fdr_correction,
    compute_hypothesis_test,
    compute_ror_and_ci,
    detect_signals,
)


class TestSignalDetectionMath(unittest.TestCase):
    """Tests for ROR, 95% CI, Haldane-Anscombe correction, p-values, and FDR."""

    def test_compute_ror_and_ci_known_values(self) -> None:
        # Known 2x2 table: a=20, b=80, c=10, d=190
        # ROR = (20 * 190) / (80 * 10) = 3800 / 800 = 4.75
        stats = compute_ror_and_ci(a=20, b=80, c=10, d=190)
        self.assertFalse(stats["haldane_correction_applied"])
        self.assertAlmostEqual(stats["ror"], 4.75, places=4)

        expected_se = math.sqrt(1 / 20 + 1 / 80 + 1 / 10 + 1 / 190)
        self.assertAlmostEqual(stats["log_ror_se"], expected_se, places=4)
        self.assertGreater(stats["ror_ci_lower"], 1.0)
        self.assertGreater(stats["ror_ci_upper"], stats["ror"])

    def test_compute_ror_and_ci_zero_cell_triggers_haldane_anscombe(self) -> None:
        # Zero in cell c (event only observed with this drug)
        stats = compute_ror_and_ci(a=10, b=90, c=0, d=200)
        self.assertTrue(stats["haldane_correction_applied"])
        expected_ror = (10.5 * 200.5) / (90.5 * 0.5)
        self.assertAlmostEqual(stats["ror"], expected_ror, places=4)
        self.assertTrue(math.isfinite(stats["ror_ci_lower"]))
        self.assertTrue(math.isfinite(stats["ror_ci_upper"]))

    def test_compute_ror_rejects_negative_cells(self) -> None:
        with self.assertRaises(ValueError):
            compute_ror_and_ci(a=-1, b=10, c=5, d=50)

    def test_hypothesis_test_selects_fisher_for_small_expected_counts(self) -> None:
        p_val, test_used = compute_hypothesis_test(a=5, b=15, c=0, d=80)
        self.assertEqual(test_used, "fishers_exact")
        self.assertLess(p_val, 0.001)

    def test_hypothesis_test_selects_chi_square_for_large_expected_counts(self) -> None:
        p_val, test_used = compute_hypothesis_test(a=50, b=150, c=30, d=370)
        self.assertEqual(test_used, "chi_square")
        self.assertLess(p_val, 0.001)

    def test_apply_fdr_correction_adjusts_p_values_and_flags_signals(self) -> None:
        df = pd.DataFrame(
            [
                {"drug_name": "SEMAGLUTIDE", "meddra_pt": "Nausea", "a": 25, "ror": 5.0, "ror_ci_lower": 2.1, "p_value": 0.0001},
                {"drug_name": "SEMAGLUTIDE", "meddra_pt": "Headache", "a": 5, "ror": 1.4, "ror_ci_lower": 0.8, "p_value": 0.40},
                {"drug_name": "TIRZEPATIDE", "meddra_pt": "Rash", "a": 4, "ror": 1.1, "ror_ci_lower": 0.4, "p_value": 0.85},
            ]
        )
        adjusted = apply_fdr_correction(df, alpha=0.05, min_reports=3)

        # FDR q-values must always be >= raw p-values
        self.assertTrue((adjusted["fdr_q_value"] >= adjusted["p_value"]).all())

        # Only Nausea should be flagged as a significant signal
        nausea_row = adjusted[adjusted["meddra_pt"] == "Nausea"].iloc[0]
        headache_row = adjusted[adjusted["meddra_pt"] == "Headache"].iloc[0]
        self.assertTrue(bool(nausea_row["is_signal"]))
        self.assertFalse(bool(headache_row["is_signal"]))

    def test_apply_fdr_correction_handles_empty_dataframe(self) -> None:
        empty = pd.DataFrame(columns=["drug_name", "meddra_pt", "a", "ror", "ror_ci_lower", "p_value"])
        out = apply_fdr_correction(empty)
        self.assertTrue(out.empty)
        self.assertIn("fdr_q_value", out.columns)
        self.assertIn("is_signal", out.columns)


class TestSignalDetectionEndToEnd(unittest.TestCase):
    """End-to-end test building 2x2 tables from a temporary SQLite database."""

    def test_detect_signals_end_to_end_on_temp_sqlite(self) -> None:
        glp1_records = []
        # 12 Semaglutide reports: 10 with Nausea, 2 with Fatigue
        for i in range(12):
            reaction = "Nausea" if i < 10 else "Fatigue"
            glp1_records.append(
                {
                    "safetyreportid": f"G{i}",
                    "safetyreportversion": "1",
                    "receivedate": "20260930",
                    "serious": "1",
                    "patient": {
                        "drug": [
                            {
                                "medicinalproduct": "OZEMPIC",
                                "drugcharacterization": "1",
                                "openfda": {"generic_name": ["SEMAGLUTIDE"]},
                            }
                        ],
                        "reaction": [{"reactionmeddrapt": reaction}],
                    },
                }
            )

        bg_records = []
        # 40 background reports: 2 with Nausea, 38 with Pruritus
        for i in range(40):
            reaction = "Nausea" if i < 2 else "Pruritus"
            bg_records.append(
                {
                    "safetyreportid": f"B{i}",
                    "safetyreportversion": "1",
                    "receivedate": "20260930",
                    "serious": "2",
                    "patient": {
                        "drug": [
                            {
                                "medicinalproduct": "DUPIXENT",
                                "drugcharacterization": "1",
                                "openfda": {"generic_name": ["DUPILUMAB"]},
                            }
                        ],
                        "reaction": [{"reactionmeddrapt": reaction}],
                    },
                }
            )

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = Path(tmpdir) / "test_faers.db"
            load_into_sqlite({"glp1": glp1_records, "background": bg_records}, db_path=db_path)

            results = detect_signals(db_path=db_path, min_reports=3, alpha=0.05)
            self.assertEqual(len(results), 1)

            row = results.iloc[0]
            self.assertEqual(row["drug_name"], "SEMAGLUTIDE")
            self.assertEqual(row["meddra_pt"], "Nausea")
            self.assertEqual((row["a"], row["b"], row["c"], row["d"]), (10, 2, 2, 38))
            self.assertEqual(row["a"] + row["b"] + row["c"] + row["d"], 52)
            self.assertTrue(bool(row["is_signal"]))
            self.assertGreater(row["ror"], 50.0)


if __name__ == "__main__":
    unittest.main()
