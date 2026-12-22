"""Phase 2 ETL loader: normalizes cached openFDA FAERS JSON into a 3NF SQLite DB.

Key design guarantees:
- Deterministic deduplication by ``safetyreportid`` (keeps highest
  ``safetyreportversion``; breaks ties in favor of the ``glp1`` cohort).
- Drug name normalization using ``openfda.generic_name`` with a curated
  brand-to-generic fallback map for target GLP-1 receptor agonists.
- Full Data Quality transparency: every malformed record, duplicate ID, and
  missing demographic count is recorded in the ``qc_audit_log`` table.
"""

from __future__ import annotations

import argparse
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from src.fetch_faers import (
    BACKGROUND_CACHE_FILE,
    GLP1_CACHE_FILE,
    PROJECT_ROOT,
    TARGET_GLP1_DRUGS,
)
from src.qc_audit import load_cached_cohort

SCHEMA_PATH = PROJECT_ROOT / "sql" / "schema.sql"
ANALYTICS_SQL_PATH = PROJECT_ROOT / "sql" / "analytics_queries.sql"
DEFAULT_DB_PATH = PROJECT_ROOT / "data" / "faers.db"

TARGET_GLP1_SET: frozenset[str] = frozenset(TARGET_GLP1_DRUGS)

# Curated fallback mapping when openFDA enrichment is absent for a GLP-1 brand
BRAND_TO_GENERIC_MAP: dict[str, str] = {
    "OZEMPIC": "SEMAGLUTIDE",
    "WEGOVY": "SEMAGLUTIDE",
    "RYBELSUS": "SEMAGLUTIDE",
    "SEMAGLUTIDE": "SEMAGLUTIDE",
    "VICTOZA": "LIRAGLUTIDE",
    "SAXENDA": "LIRAGLUTIDE",
    "LIRAGLUTIDE": "LIRAGLUTIDE",
    "MOUNJARO": "TIRZEPATIDE",
    "ZEPBOUND": "TIRZEPATIDE",
    "TIRZEPATIDE": "TIRZEPATIDE",
    "TRULICITY": "DULAGLUTIDE",
    "DULAGLUTIDE": "DULAGLUTIDE",
}

SEX_CODE_MAP: dict[str, str] = {
    "1": "Male",
    "2": "Female",
    "0": "Unknown",
}

DRUG_ROLE_MAP: dict[str, str] = {
    "1": "Primary Suspect",
    "2": "Concomitant",
    "3": "Interacting",
}


def parse_float(value: Any) -> float | None:
    """Safely convert a FAERS numeric string to float, returning None if invalid."""
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def parse_int_flag(value: Any) -> int | None:
    """Convert FAERS '1'/'2' seriousness flags to 1 (Yes), 0 (No), or None."""
    if value is None:
        return None
    text = str(value).strip()
    if text == "1":
        return 1
    if text == "2":
        return 0
    return None


def parse_version(value: Any) -> int:
    """Parse ``safetyreportversion`` as an integer (defaults to 1 if missing)."""
    if value is None:
        return 1
    try:
        return int(str(value).strip())
    except ValueError:
        return 1


def derive_quarter(receivedate: Any) -> str | None:
    """Convert a FAERS ``YYYYMMDD`` date string into ``YYYY-Q#`` format."""
    if receivedate is None:
        return None
    text = str(receivedate).strip()
    if len(text) < 6 or not text[:6].isdigit():
        return None
    year = text[:4]
    month = int(text[4:6])
    if not 1 <= month <= 12:
        return None
    quarter = ((month - 1) // 3) + 1
    return f"{year}-Q{quarter}"


def normalize_drug_name(drug_entry: dict[str, Any]) -> tuple[str, str, int]:
    """Return ``(raw_drug_name, canonical_generic_name, is_target_glp1)``.

    Resolution order:
      1. Inspect ``drug_entry['openfda']['generic_name']``; if any target GLP-1
         generic is present, return it immediately.
      2. Check the curated GLP-1 brand-to-generic fallback map against
         ``medicinalproduct`` (handles variants like ``ZEPBOUND KWIKPEN``).
      3. Otherwise use the first ``openfda.generic_name`` entry if available.
      4. Fall back to the uppercased ``medicinalproduct`` string.
    """
    raw_name = str(drug_entry.get("medicinalproduct") or "UNKNOWN").strip()
    raw_upper = raw_name.upper()

    openfda = drug_entry.get("openfda")
    generic_candidates: list[str] = []
    if isinstance(openfda, dict):
        raw_generics = openfda.get("generic_name")
        if isinstance(raw_generics, list):
            generic_candidates = [
                str(g).strip().upper() for g in raw_generics if str(g).strip()
            ]

    for candidate in generic_candidates:
        for target in TARGET_GLP1_DRUGS:
            if target in candidate:
                return raw_name, target, 1

    for brand_key, canonical in BRAND_TO_GENERIC_MAP.items():
        if brand_key in raw_upper:
            return raw_name, canonical, 1

    if generic_candidates:
        return raw_name, generic_candidates[0], 0

    return raw_name, raw_upper, 0


def deduplicate_reports(
    records_by_cohort: dict[str, list[Any]],
) -> tuple[list[tuple[str, dict[str, Any]]], list[dict[str, Any]]]:
    """Deduplicate raw FAERS records by ``safetyreportid`` and log QC issues.

    When duplicate ``safetyreportid`` values occur, keeps the record with the
    higher ``safetyreportversion``; on a version tie, prefers the ``glp1`` cohort.

    Returns:
        Tuple of ``(deduplicated_records, qc_events)`` where each deduplicated
        item is ``(cohort_source, record_dict)``.
    """
    selected: dict[str, tuple[str, dict[str, Any], int]] = {}
    qc_events: list[dict[str, Any]] = []

    malformed_non_dict = 0
    missing_id_count = 0
    duplicate_count = 0
    cross_cohort_dups = 0
    within_cohort_dups = 0

    for cohort_name, records in records_by_cohort.items():
        for rec in records:
            if not isinstance(rec, dict):
                malformed_non_dict += 1
                continue

            raw_id = rec.get("safetyreportid")
            if raw_id is None or str(raw_id).strip() == "":
                missing_id_count += 1
                continue

            report_id = str(raw_id).strip()
            version = parse_version(rec.get("safetyreportversion"))

            if report_id not in selected:
                selected[report_id] = (cohort_name, rec, version)
            else:
                duplicate_count += 1
                existing_cohort, _, existing_version = selected[report_id]
                if existing_cohort == cohort_name:
                    within_cohort_dups += 1
                else:
                    cross_cohort_dups += 1

                should_replace = version > existing_version or (
                    version == existing_version
                    and cohort_name == "glp1"
                    and existing_cohort != "glp1"
                )
                if should_replace:
                    selected[report_id] = (cohort_name, rec, version)

    qc_events.extend(
        [
            {
                "stage": "deduplication",
                "issue_type": "malformed_non_dict_record",
                "affected_count": malformed_non_dict,
                "details": "Non-dictionary entries skipped before loading.",
            },
            {
                "stage": "deduplication",
                "issue_type": "missing_safetyreportid",
                "affected_count": missing_id_count,
                "details": "Records missing a valid safetyreportid primary key.",
            },
            {
                "stage": "deduplication",
                "issue_type": "duplicate_safetyreportid_removed",
                "affected_count": duplicate_count,
                "details": (
                    f"Removed {duplicate_count} duplicate records "
                    f"(cross_cohort={cross_cohort_dups}, within_cohort={within_cohort_dups}); "
                    f"retained highest safetyreportversion."
                ),
            },
        ]
    )

    deduped = [(cohort, rec) for cohort, rec, _ in selected.values()]
    return deduped, qc_events


def initialize_database(conn: sqlite3.Connection, schema_path: Path = SCHEMA_PATH) -> None:
    """Create the 3NF SQLite tables and indexes from ``sql/schema.sql``."""
    schema_sql = schema_path.read_text(encoding="utf-8")
    conn.executescript(schema_sql)


def load_into_sqlite(
    records_by_cohort: dict[str, list[Any]],
    db_path: Path = DEFAULT_DB_PATH,
    schema_path: Path = SCHEMA_PATH,
) -> dict[str, Any]:
    """Run the full Phase 2 ETL pipeline and persist into SQLite.

    Returns:
        Summary dictionary with row counts for all 4 tables.
    """
    run_ts = datetime.now(timezone.utc).isoformat()
    raw_total = sum(len(recs) for recs in records_by_cohort.values())
    deduped_records, qc_events = deduplicate_reports(records_by_cohort)

    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    try:
        conn.execute("PRAGMA foreign_keys = ON;")
        initialize_database(conn, schema_path=schema_path)

        report_rows: list[tuple[Any, ...]] = []
        drug_rows: list[tuple[Any, ...]] = []
        reaction_rows: list[tuple[Any, ...]] = []

        missing_age = 0
        missing_sex = 0
        missing_weight = 0
        invalid_date = 0

        for cohort_source, rec in deduped_records:
            report_id = str(rec["safetyreportid"]).strip()
            version = parse_version(rec.get("safetyreportversion"))
            receivedate = str(rec.get("receivedate") or "").strip() or None
            receive_quarter = derive_quarter(receivedate)
            if receive_quarter is None:
                invalid_date += 1

            patient = rec.get("patient") if isinstance(rec.get("patient"), dict) else {}

            age = parse_float(patient.get("patientonsetage"))
            if age is None:
                missing_age += 1
            age_unit = str(patient.get("patientonsetageunit") or "").strip() or None

            raw_sex = str(patient.get("patientsex") or "").strip()
            sex_label = SEX_CODE_MAP.get(raw_sex)
            if sex_label is None or sex_label == "Unknown":
                missing_sex += 1

            weight = parse_float(patient.get("patientweight"))
            if weight is None:
                missing_weight += 1

            report_rows.append(
                (
                    report_id,
                    version,
                    receivedate,
                    receive_quarter,
                    cohort_source,
                    age,
                    age_unit,
                    sex_label,
                    weight,
                    parse_int_flag(rec.get("serious")),
                    parse_int_flag(rec.get("seriousnessdeath")),
                    parse_int_flag(rec.get("seriousnesshospitalization")),
                    parse_int_flag(rec.get("seriousnesslifethreatening")),
                    parse_int_flag(rec.get("seriousnessdisabling")),
                    parse_int_flag(rec.get("seriousnesscongenitalanomali")),
                    parse_int_flag(rec.get("seriousnessother")),
                )
            )

            drugs = patient.get("drug") if isinstance(patient.get("drug"), list) else []
            for drug in drugs:
                if not isinstance(drug, dict):
                    continue
                raw_name, generic_name, is_glp1 = normalize_drug_name(drug)
                role_code = str(drug.get("drugcharacterization") or "").strip()
                role_label = DRUG_ROLE_MAP.get(role_code, "Unknown")
                drug_rows.append(
                    (report_id, raw_name, generic_name, role_label, is_glp1)
                )

            reactions = (
                patient.get("reaction")
                if isinstance(patient.get("reaction"), list)
                else []
            )
            for reaction in reactions:
                if not isinstance(reaction, dict):
                    continue
                meddra_pt = str(reaction.get("reactionmeddrapt") or "").strip()
                if not meddra_pt:
                    continue
                outcome = str(reaction.get("reactionoutcome") or "").strip() or None
                reaction_rows.append((report_id, meddra_pt, outcome))

        conn.executemany(
            """
            INSERT INTO reports (
                safetyreportid, safetyreportversion, receivedate, receive_quarter,
                cohort_source, patient_age, patient_age_unit, patient_sex, patient_weight,
                serious, serious_death, serious_hospitalization, serious_life_threatening,
                serious_disabling, serious_congenital_anomali, serious_other
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            report_rows,
        )
        conn.executemany(
            """
            INSERT INTO drugs (
                safetyreportid, raw_drug_name, generic_name,
                drug_characterization, is_target_glp1
            ) VALUES (?, ?, ?, ?, ?)
            """,
            drug_rows,
        )
        conn.executemany(
            """
            INSERT INTO reactions (safetyreportid, meddra_pt, reaction_outcome)
            VALUES (?, ?, ?)
            """,
            reaction_rows,
        )

        qc_events.extend(
            [
                {
                    "stage": "load_summary",
                    "issue_type": "raw_records_ingested",
                    "affected_count": raw_total,
                    "details": "Total raw JSON records read across all cohorts.",
                },
                {
                    "stage": "load_summary",
                    "issue_type": "unique_reports_loaded",
                    "affected_count": len(report_rows),
                    "details": "Unique safetyreportid rows inserted into reports table.",
                },
                {
                    "stage": "missingness",
                    "issue_type": "missing_patient_age",
                    "affected_count": missing_age,
                    "details": "Unique reports missing patientonsetage.",
                },
                {
                    "stage": "missingness",
                    "issue_type": "missing_or_unknown_patient_sex",
                    "affected_count": missing_sex,
                    "details": "Unique reports with null or Unknown ('0') patientsex.",
                },
                {
                    "stage": "missingness",
                    "issue_type": "missing_patient_weight",
                    "affected_count": missing_weight,
                    "details": "Unique reports missing patientweight.",
                },
                {
                    "stage": "missingness",
                    "issue_type": "invalid_or_missing_receivedate",
                    "affected_count": invalid_date,
                    "details": "Unique reports where receive_quarter could not be parsed.",
                },
            ]
        )

        conn.executemany(
            """
            INSERT INTO qc_audit_log (
                run_timestamp_utc, stage, issue_type, affected_count, details
            ) VALUES (?, ?, ?, ?, ?)
            """,
            [
                (
                    run_ts,
                    ev["stage"],
                    ev["issue_type"],
                    ev["affected_count"],
                    ev["details"],
                )
                for ev in qc_events
            ],
        )
        conn.commit()
    finally:
        conn.close()

    return {
        "db_path": str(db_path),
        "raw_records_read": raw_total,
        "reports_loaded": len(report_rows),
        "drugs_loaded": len(drug_rows),
        "reactions_loaded": len(reaction_rows),
        "qc_audit_entries": len(qc_events),
    }


def run_analytics_queries(
    db_path: Path = DEFAULT_DB_PATH,
    analytics_sql_path: Path = ANALYTICS_SQL_PATH,
) -> list[tuple[str, list[str], list[tuple[Any, ...]]]]:
    """Execute each semicolon-separated analytical SELECT query in ``analytics_queries.sql``."""
    raw_sql = analytics_sql_path.read_text(encoding="utf-8")
    statements = [stmt.strip() for stmt in raw_sql.split(";") if stmt.strip()]

    results: list[tuple[str, list[str], list[tuple[Any, ...]]]] = []
    conn = sqlite3.connect(db_path)
    try:
        cur = conn.cursor()
        for idx, stmt in enumerate(statements, start=1):
            # Extract first comment title line if present
            title = f"Query {idx}"
            for line in stmt.splitlines():
                stripped = line.strip()
                if stripped.startswith("-- Query"):
                    title = stripped.lstrip("- ").strip()
                    break
            cur.execute(stmt)
            columns = [desc[0] for desc in cur.description] if cur.description else []
            rows = cur.fetchall()
            results.append((title, columns, rows))
    finally:
        conn.close()
    return results


def print_load_summary(summary: dict[str, Any]) -> None:
    """Print a concise summary of the Phase 2 SQLite ETL load."""
    print("=" * 72)
    print("PHASE 2 SQLITE 3NF DATABASE LOAD SUMMARY")
    print("=" * 72)
    print(f"  Database path        : {summary['db_path']}")
    print(f"  Raw JSON records read: {summary['raw_records_read']}")
    print(f"  reports rows loaded  : {summary['reports_loaded']}")
    print(f"  drugs rows loaded    : {summary['drugs_loaded']}")
    print(f"  reactions rows loaded: {summary['reactions_loaded']}")
    print(f"  qc_audit_log entries : {summary['qc_audit_entries']}")
    print("=" * 72)


def print_analytics_preview(
    query_results: list[tuple[str, list[str], list[tuple[Any, ...]]]],
    max_rows: int = 12,
) -> None:
    """Print formatted tables for each analytical SQL query result."""
    for title, columns, rows in query_results:
        print("\n" + "-" * 72)
        print(title)
        print("-" * 72)
        print(" | ".join(f"{col:<22}" for col in columns))
        print("-" * 72)
        for row in rows[:max_rows]:
            print(" | ".join(f"{str(val):<22}" for val in row))
        if len(rows) > max_rows:
            print(f"... ({len(rows) - max_rows} more rows)")


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the SQLite loader."""
    parser = argparse.ArgumentParser(
        description="Load cached openFDA FAERS JSON into a normalized 3NF SQLite database."
    )
    parser.add_argument(
        "--db-path",
        type=Path,
        default=DEFAULT_DB_PATH,
        help="Destination SQLite database file (default: data/faers.db).",
    )
    parser.add_argument(
        "--run-analytics",
        action="store_true",
        help="Also execute and print sql/analytics_queries.sql after loading.",
    )
    return parser.parse_args()


def main() -> None:
    """Entry point for Phase 2 database build and optional analytics preview."""
    args = parse_args()
    glp1_name, glp1_records = load_cached_cohort(GLP1_CACHE_FILE)
    bg_name, bg_records = load_cached_cohort(BACKGROUND_CACHE_FILE)

    summary = load_into_sqlite(
        records_by_cohort={glp1_name: glp1_records, bg_name: bg_records},
        db_path=args.db_path,
    )
    print_load_summary(summary)

    if args.run_analytics:
        query_results = run_analytics_queries(db_path=args.db_path)
        print_analytics_preview(query_results)


if __name__ == "__main__":
    main()
