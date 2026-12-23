"""Unit tests for Phase 4 Streamlit + Plotly dashboard helper functions."""

from __future__ import annotations

import math
import unittest

import pandas as pd
import plotly.graph_objects as go

from app.dashboard import (
    CLINICAL_DISCLAIMER,
    build_forest_figure,
    build_safety_brief_markdown,
    build_volcano_figure,
    prepare_volcano_data,
)


class TestDashboardHelpers(unittest.TestCase):
    """Tests for Volcano/Forest plot data prep and Markdown Safety Signal Brief."""

    def setUp(self) -> None:
        self.sample_df = pd.DataFrame(
            [
                {
                    "drug_name": "SEMAGLUTIDE",
                    "meddra_pt": "Impaired gastric emptying",
                    "a": 13,
                    "b": 25,
                    "c": 9,
                    "d": 929,
                    "ror": 60.45,
                    "ror_ci_lower": 23.00,
                    "ror_ci_upper": 158.85,
                    "haldane_correction_applied": False,
                    "test_used": "fishers_exact",
                    "p_value": 0.0,
                    "fdr_q_value": 0.0,
                    "is_signal": True,
                },
                {
                    "drug_name": "TIRZEPATIDE",
                    "meddra_pt": "Headache",
                    "a": 5,
                    "b": 459,
                    "c": 12,
                    "d": 500,
                    "ror": 0.45,
                    "ror_ci_lower": 0.16,
                    "ror_ci_upper": 1.29,
                    "haldane_correction_applied": False,
                    "test_used": "chi_square",
                    "p_value": 0.20,
                    "fdr_q_value": 0.45,
                    "is_signal": False,
                },
            ]
        )

    def test_prepare_volcano_data_clamps_zero_fdr_without_infinity(self) -> None:
        volcano_df = prepare_volcano_data(self.sample_df)
        self.assertIn("log2_ror", volcano_df.columns)
        self.assertIn("neg_log10_fdr", volcano_df.columns)
        self.assertTrue(all(math.isfinite(x) for x in volcano_df["log2_ror"]))
        self.assertTrue(all(math.isfinite(y) for y in volcano_df["neg_log10_fdr"]))
        # fdr_q_value == 0.0 clamped to 1e-10 -> -log10(1e-10) == 10.0
        self.assertAlmostEqual(volcano_df.iloc[0]["neg_log10_fdr"], 10.0, places=4)

    def test_build_volcano_and_forest_figures_return_plotly_figures(self) -> None:
        volcano_fig = build_volcano_figure(self.sample_df, alpha=0.05)
        forest_fig = build_forest_figure(self.sample_df, max_items=10)
        self.assertIsInstance(volcano_fig, go.Figure)
        self.assertIsInstance(forest_fig, go.Figure)
        self.assertGreater(len(volcano_fig.data), 0)
        self.assertGreater(len(forest_fig.data), 0)

    def test_build_figures_handle_empty_dataframe_gracefully(self) -> None:
        empty = pd.DataFrame(columns=self.sample_df.columns)
        self.assertIsInstance(build_volcano_figure(empty), go.Figure)
        self.assertIsInstance(build_forest_figure(empty), go.Figure)

    def test_build_safety_brief_markdown_contains_disclaimer_and_signals(self) -> None:
        brief = build_safety_brief_markdown(
            self.sample_df,
            qc_summary={
                "date_range": {"min_receivedate": "20260928", "max_receivedate": "20260930"},
                "duplicates": {"unique_safetyreportids": 976, "duplicate_occurrences": 24},
            },
        )
        self.assertIn(CLINICAL_DISCLAIMER, brief)
        self.assertIn("SEMAGLUTIDE", brief)
        self.assertIn("Impaired gastric emptying", brief)
        self.assertIn("976", brief)


if __name__ == "__main__":
    unittest.main()
