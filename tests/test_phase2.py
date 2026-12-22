"""Unit tests for Phase 2 3NF SQLite schema, ETL loader, and analytical SQL queries."""

from __future__ import annotations

import sqlite3
import tempfile
import unittest
from pathlib import Path

from src.load_db import (
    deduplicate_reports,
    derive_quarter,
    load_into_sqlite,
    normalize_drug_name,
    run_analytics_queries,
)


class TestPhase2Helpers(unittest.TestCase):
    """Tests for normalization, quarter parsing, and deterministic deduplication."""

    def test_derive_quarter_parses_valid_and_invalid_dates(self) -> None:
        self.assertEqual(derive_quarter("20260115"), "2026-Q1")
        self.assertEqual(derive_quarter("20260630"), "2026-Q2")
        self.assertEqual(derive_quarter("20260930"), "2026-Q3")
        self.assertEqual(derive_quarter("20261201"), "2026-Q4")
        self.assertIsNone(derive_quarter(None))
        self.assertIsNone(derive_quarter("20261301"))
        self.assertIsNone(derive_quarter("bad"))

    def test_normalize_drug_name_maps_openfda_and_brand_fallbacks(self) -> None:
        # Case 1: openfda.generic_name contains target GLP-1
        raw, generic, is_glp1 = normalize_drug_name(
            {
                "medicinalproduct": "ZEPBOUND KWIKPEN",
                "openfda": {"generic_name": ["TIRZEPATIDE"]},
            }
        )
        self.assertEqual((raw, generic, is_glp1), ("ZEPBOUND KWIKPEN", "TIRZEPATIDE", 1))

        # Case 2: openfda missing, brand fallback still catches Ozempic -> SEMAGLUTIDE
        raw2, generic2, is_glp1_2 = normalize_drug_name({"medicinalproduct": "Ozempic 1mg"})
        self.assertEqual((raw2, generic2, is_glp1_2), ("Ozempic 1mg", "SEMAGLUTIDE", 1))

        # Case 3: Non-GLP-1 drug
        raw3, generic3, is_glp1_3 = normalize_drug_name(
            {
                "medicinalproduct": "DUPIXENT",
                "openfda": {"generic_name": ["DUPILUMAB"]},
            }
        )
        self.assertEqual((raw3, generic3, is_glp1_3), ("DUPIXENT", "DUPILUMAB", 0))

    def test_deduplicate_reports_keeps_higher_version_and_logs_qc(self) -> None:
        records_by_cohort = {
            "glp1": [
                {"safetyreportid": "101", "safetyreportversion": "1", "serious": "2"},
                {"safetyreportid": "101", "safetyreportversion": "2", "serious": "1"},
                "corrupt_entry",
            ],
            "background": [
                # Cross-cohort overlap with same version 2 -> glp1 should win tie
                {"safetyreportid": "101", "safetyreportversion": "2", "serious": "2"},
                {"safetyreportid": "202", "safetyreportversion": "1", "serious": "1"},
                {"receivedate": "20260930"},  # Missing safetyreportid
            ],
        }
        deduped, qc_events = deduplicate_reports(records_by_cohort)
        self.assertEqual(len(deduped), 2)

        by_id = {rec["safetyreportid"]: (cohort, rec) for cohort, rec in deduped}
        self.assertEqual(by_id["101"][0], "glp1")
        self.assertEqual(by_id["101"][1]["safetyreportversion"], "2")
        self.assertEqual(by_id["101"][1]["serious"], "1")

        qc_map = {ev["issue_type"]: ev["affected_count"] for ev in qc_events}
        self.assertEqual(qc_map["malformed_non_dict_record"], 1)
        self.assertEqual(qc_map["missing_safetyreportid"], 1)
        self.assertEqual(qc_map["duplicate_safetyreportid_removed"], 2)


class TestPhase2DatabaseAndAnalytics(unittest.TestCase):
    """End-to-end tests for SQLite 3NF load and CTE/window analytical queries."""

    def test_load_into_sqlite_and_run_analytics_queries(self) -> None:
        sample_records = {
            "glp1": [
                {
                    "safetyreportid": "1001",
                    "safetyreportversion": "1",
                    "receivedate": "20260315",
                    "serious": "1",
                    "seriousnesshospitalization": "1",
                    "seriousnessdeath": "2",
                    "patient": {
                        "patientonsetage": "52",
                        "patientsex": "2",
                        "patientweight": "90",
                        "drug": [
                            {
                                "medicinalproduct": "ZEPBOUND",
                                "drugcharacterization": "1",
                                "openfda": {"generic_name": ["TIRZEPATIDE"]},
                            },
                            {
                                # Same drug listed twice in one report (should count as 1 report)
                                "medicinalproduct": "ZEPBOUND KWIKPEN",
                                "drugcharacterization": "1",
                                "openfda": {"generic_name": ["TIRZEPATIDE"]},
                            },
                        ],
                        "reaction": [
                            {"reactionmeddrapt": "Nausea"},
                            {"reactionmeddrapt": "Vomiting"},
                        ],
                    },
                },
                {
                    "safetyreportid": "1002",
                    "safetyreportversion": "1",
                    "receivedate": "20260920",
                    "serious": "2",
                    "seriousnesshospitalization": "2",
                    "seriousnessdeath": "2",
                    "patient": {
                        "patientsex": "1",
                        "drug": [
                            {
                                "medicinalproduct": "OZEMPIC",
                                "drugcharacterization": "1",
                                "openfda": {"generic_name": ["SEMAGLUTIDE"]},
                            }
                        ],
                        "reaction": [{"reactionmeddrapt": "Nausea"}],
                    },
                },
            ],
            "background": [
                # Duplicate of 1002 (cross-cohort overlap)
                {
                    "safetyreportid": "1002",
                    "safetyreportversion": "1",
                    "receivedate": "20260920",
                    "serious": "2",
                    "patient": {
                        "drug": [{"medicinalproduct": "OZEMPIC"}],
                        "reaction": [{"reactionmeddrapt": "Nausea"}],
                    },
                },
                {
                    "safetyreportid": "2001",
                    "safetyreportversion": "1",
                    "receivedate": "20260925",
                    "serious": "1",
                    "seriousnessdeath": "1",
                    "patient": {
                        "drug": [
                            {
                                "medicinalproduct": "DUPIXENT",
                                "drugcharacterization": "1",
                                "openfda": {"generic_name": ["DUPILUMAB"]},
                            }
                        ],
                        "reaction": [{"reactionmeddrapt": "Pruritus"}],
                    },
                },
            ],
        }

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = Path(tmpdir) / "test_faers.db"
            summary = load_into_sqlite(sample_records, db_path=db_path)

            self.assertEqual(summary["raw_records_read"], 4)
            self.assertEqual(summary["reports_loaded"], 3)
            self.assertEqual(summary["drugs_loaded"], 4)
            self.assertEqual(summary["reactions_loaded"], 4)

            # Verify foreign key constraint is active and qc_audit_log populated
            conn = sqlite3.connect(db_path)
            try:
                cur = conn.cursor()
                cur.execute(
                    "SELECT affected_count FROM qc_audit_log WHERE issue_type = 'duplicate_safetyreportid_removed'"
                )
                self.assertEqual(cur.fetchone()[0], 1)
            finally:
                conn.close()

            # Verify all 3 analytical SQL queries run cleanly and return expected shapes
            query_results = run_analytics_queries(db_path=db_path)
            self.assertEqual(len(query_results), 3)

            # Query 1: TIRZEPATIDE + Nausea should have report_count = 1 (not 2 despite 2 drug rows)
            _, _, q1_rows = query_results[0]
            tirz_nausea = [r for r in q1_rows if r[0] == "TIRZEPATIDE" and r[2] == "Nausea"]
            self.assertEqual(len(tirz_nausea), 1)
            self.assertEqual(tirz_nausea[0][3], 1)

            # Query 2: Serious outcome rates has 3 groups (TIRZEPATIDE, SEMAGLUTIDE, BACKGROUND_NON_GLP1)
            _, _, q2_rows = query_results[1]
            groups = {r[1] for r in q2_rows}
            self.assertEqual(groups, {"TIRZEPATIDE", "SEMAGLUTIDE", "BACKGROUND_NON_GLP1"})

            # Query 3: Quarterly trends has cumulative_reports and qoq_change
            _, _, q3_rows = query_results[2]
            glp1_q3 = [r for r in q3_rows if r[0] == "2026-Q3" and r[1] == "GLP-1"]
            self.assertEqual(glp1_q3[0][4], 2)  # cumulative_reports across Q1 + Q3
            self.assertEqual(glp1_q3[0][5], 0)  # qoq_change: 1 - 1 = 0


if __name__ == "__main__":
    unittest.main()
