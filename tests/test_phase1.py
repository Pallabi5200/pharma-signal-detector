"""Unit tests for Phase 1 FAERS ingestion and Data Quality (QC) audit modules."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from src.fetch_faers import (
    build_background_search_query,
    build_glp1_search_query,
    fetch_paginated_events,
    load_or_fetch_cohort,
    summarize_ingestion,
)
from src.qc_audit import audit_records, format_qc_report


class TestFetchFaers(unittest.TestCase):
    """Tests for openFDA query construction, pagination, and local caching."""

    def test_build_glp1_search_query_contains_all_target_drugs(self) -> None:
        query = build_glp1_search_query()
        for drug in ("SEMAGLUTIDE", "LIRAGLUTIDE", "TIRZEPATIDE", "DULAGLUTIDE"):
            self.assertIn(f'patient.drug.openfda.generic_name:"{drug}"', query)
        self.assertIn("receivedate:[", query)

    def test_build_background_search_query_has_date_window(self) -> None:
        query = build_background_search_query("20240101", "20241231")
        self.assertEqual(query, "receivedate:[20240101 TO 20241231]")

    def test_fetch_paginated_events_respects_target_count_and_pages(self) -> None:
        mock_session = MagicMock()
        page_1 = MagicMock(status_code=200)
        page_1.json.return_value = {"results": [{"safetyreportid": "1"}, {"safetyreportid": "2"}]}
        page_2 = MagicMock(status_code=200)
        page_2.json.return_value = {"results": [{"safetyreportid": "3"}]}
        mock_session.get.side_effect = [page_1, page_2]

        records = fetch_paginated_events(
            search_query="receivedate:[20240101 TO 20241231]",
            target_count=3,
            page_size=2,
            delay_seconds=0.0,
            session=mock_session,
        )
        self.assertEqual(len(records), 3)
        self.assertEqual(mock_session.get.call_count, 2)

    def test_fetch_paginated_events_handles_404_gracefully(self) -> None:
        mock_session = MagicMock()
        not_found = MagicMock(status_code=404)
        mock_session.get.return_value = not_found

        records = fetch_paginated_events(
            search_query="nonexistent",
            target_count=10,
            page_size=5,
            delay_seconds=0.0,
            session=mock_session,
        )
        self.assertEqual(records, [])

    def test_load_or_fetch_cohort_uses_cache_when_present(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            cache_file = Path(tmpdir) / "test_cache.json"
            cached_payload = {
                "cohort": "glp1",
                "record_count": 1,
                "results": [{"safetyreportid": "1001", "receivedate": "20250101"}],
            }
            cache_file.write_text(json.dumps(cached_payload), encoding="utf-8")

            with patch("src.fetch_faers.fetch_paginated_events") as mock_fetch:
                result = load_or_fetch_cohort(
                    cohort_name="glp1",
                    search_query="dummy",
                    cache_path=cache_file,
                    force_refresh=False,
                )
                mock_fetch.assert_not_called()
                self.assertEqual(result["source"], "cache")
                self.assertEqual(len(result["results"]), 1)

    def test_summarize_ingestion_counts_unique_ids_and_dates(self) -> None:
        cohorts = [
            {
                "cohort": "glp1",
                "source": "cache",
                "results": [
                    {"safetyreportid": "A1", "receivedate": "20250110"},
                    {"safetyreportid": "A2", "receivedate": "20250201"},
                ],
            },
            {
                "cohort": "background",
                "source": "cache",
                "results": [
                    {"safetyreportid": "A2", "receivedate": "20250201"},
                    {"safetyreportid": "B1", "receivedate": "20250315"},
                ],
            },
        ]
        summary = summarize_ingestion(cohorts)
        self.assertEqual(summary["total_records"], 4)
        self.assertEqual(summary["unique_safetyreportids"], 3)
        self.assertEqual(summary["min_receivedate"], "20250110")
        self.assertEqual(summary["max_receivedate"], "20250315")


class TestQcAudit(unittest.TestCase):
    """Tests for FAERS Data Quality audit logic and edge cases."""

    def test_audit_records_handles_empty_input(self) -> None:
        summary = audit_records({"glp1": [], "background": []})
        self.assertEqual(summary["total_records"], 0)
        self.assertEqual(summary["duplicates"]["duplicate_occurrences"], 0)
        self.assertEqual(summary["missingness"]["patient_age"]["missing_pct"], 0.0)

    def test_audit_records_detects_duplicates_malformed_and_missingness(self) -> None:
        glp1_records = [
            {
                "safetyreportid": "100",
                "receivedate": "20250101",
                "serious": "1",
                "seriousnesshospitalization": "1",
                "patient": {
                    "patientonsetage": "54",
                    "patientsex": "2",
                    "patientweight": "85",
                    "drug": [{"medicinalproduct": "OZEMPIC"}],
                    "reaction": [{"reactionmeddrapt": "Nausea"}],
                },
            },
            {
                # Within-cohort duplicate safetyreportid, missing age & weight, sex="0" (Unknown)
                "safetyreportid": "100",
                "receivedate": "20250105",
                "serious": "2",
                "patient": {
                    "patientsex": "0",
                    "drug": [{"medicinalproduct": "OZEMPIC"}],
                    "reaction": [{"reactionmeddrapt": "Vomiting"}],
                },
            },
            "corrupt_non_dict_entry",
        ]
        bg_records = [
            {
                # Cross-cohort overlap with ID "100", missing patient block
                "safetyreportid": "100",
                "receivedate": "20250102",
            },
            {
                # Missing safetyreportid
                "receivedate": "20250103",
                "serious": "1",
                "seriousnessdeath": "1",
                "patient": {
                    "patientonsetage": "70",
                    "drug": [{"medicinalproduct": "ASPIRIN"}],
                    "reaction": [{"reactionmeddrapt": "Nausea"}],
                },
            },
        ]

        summary = audit_records({"glp1": glp1_records, "background": bg_records}, top_n=5)

        self.assertEqual(summary["total_records"], 5)
        self.assertEqual(summary["valid_dict_records"], 4)
        self.assertEqual(summary["malformed_records"]["non_dict_entries"], 1)
        self.assertEqual(summary["malformed_records"]["missing_safetyreportid"], 1)
        self.assertEqual(summary["malformed_records"]["missing_patient_block"], 1)

        # ID "100" appears 3 times (2 in glp1, 1 in background) -> 1 unique ID, 2 dup occurrences
        dup = summary["duplicates"]
        self.assertEqual(dup["total_valid_ids"], 3)
        self.assertEqual(dup["unique_safetyreportids"], 1)
        self.assertEqual(dup["duplicate_occurrences"], 2)
        self.assertEqual(dup["distinct_duplicated_ids"], 1)
        self.assertEqual(dup["within_cohort_duplicates"]["glp1"], 1)
        self.assertEqual(dup["cross_cohort_overlap_ids"], 1)

        # Missingness across 4 valid dict records:
        # Age missing in 2/4 (50%), Sex null in 2/4 + unknown '0' in 1/4 = 3/4 (75%), Weight missing in 3/4 (75%)
        miss = summary["missingness"]
        self.assertEqual(miss["patient_age"]["missing_count"], 2)
        self.assertEqual(miss["patient_age"]["missing_pct"], 50.0)
        self.assertEqual(miss["patient_sex"]["missing_null_count"], 2)
        self.assertEqual(miss["patient_sex"]["unknown_code_0_count"], 1)
        self.assertEqual(miss["patient_sex"]["effective_unspecified_count"], 3)
        self.assertEqual(miss["patient_weight"]["missing_count"], 3)
        self.assertEqual(
            miss["seriousness_outcome_flags"]["seriousnesshospitalization"]["flagged_yes_count"],
            1,
        )
        self.assertEqual(
            miss["seriousness_outcome_flags"]["seriousnessdeath"]["flagged_yes_count"],
            1,
        )

        # Top drugs & reactions
        self.assertEqual(summary["top_raw_drug_names"][0], {"drug_name": "OZEMPIC", "mentions": 2})
        self.assertEqual(summary["top_meddra_reactions"][0], {"reaction_term": "Nausea", "mentions": 2})

        # Report formatting smoke test
        report_text = format_qc_report(summary)
        self.assertIn("FAERS PHASE 1 DATA QUALITY (QC) AUDIT REPORT", report_text)
        self.assertIn("CLINICAL DISCLAIMER", report_text)


if __name__ == "__main__":
    unittest.main()
