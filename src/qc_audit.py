"""Data Quality (QC) audit module for cached raw openFDA FAERS JSON payloads.

Inspects raw FAERS records without silently dropping malformed or duplicate
entries, producing both a plain-English console report and a structured JSON
summary under ``data/processed/qc_audit_summary.json`` for downstream audit logging.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from src.fetch_faers import BACKGROUND_CACHE_FILE, GLP1_CACHE_FILE, PROJECT_ROOT

PROCESSED_DATA_DIR = PROJECT_ROOT / "data" / "processed"
QC_SUMMARY_FILE = PROCESSED_DATA_DIR / "qc_audit_summary.json"

SERIOUSNESS_FLAGS: tuple[str, ...] = (
    "seriousnessdeath",
    "seriousnesshospitalization",
    "seriousnesslifethreatening",
    "seriousnessdisabling",
    "seriousnesscongenitalanomali",
    "seriousnessother",
)


def _is_missing(value: Any) -> bool:
    """Return True if a FAERS field value is None or an empty/whitespace string."""
    if value is None:
        return True
    if isinstance(value, str) and value.strip() == "":
        return True
    return False


def _pct(count: int, total: int) -> float:
    """Compute a percentage rounded to two decimal places, safely handling zero total."""
    if total == 0:
        return 0.0
    return round((count / total) * 100.0, 2)


def load_cached_cohort(cache_path: Path) -> tuple[str, list[Any]]:
    """Load a cached raw FAERS JSON file and return ``(cohort_name, results)``."""
    if not cache_path.exists():
        raise FileNotFoundError(
            f"Cached file not found: {cache_path}. Run `python -m src.fetch_faers` first."
        )
    with cache_path.open("r", encoding="utf-8") as fh:
        payload = json.load(fh)
    cohort_name = str(payload.get("cohort", cache_path.stem))
    results = payload.get("results", [])
    if not isinstance(results, list):
        raise ValueError(f"Expected 'results' list in {cache_path}, got {type(results).__name__}")
    return cohort_name, results


def audit_records(
    records_by_cohort: dict[str, list[Any]],
    top_n: int = 15,
) -> dict[str, Any]:
    """Run a comprehensive Data Quality audit on raw FAERS records.

    Args:
        records_by_cohort: Mapping of cohort name to raw FAERS record lists.
        top_n: Number of top raw drug names and MedDRA reaction terms to report.

    Returns:
        Structured dictionary containing counts, duplicate analysis, missingness
        metrics, malformed record logs, and top drug/reaction frequencies.
    """
    per_cohort_counts: dict[str, int] = {}
    cohort_id_sets: dict[str, set[str]] = {}

    total_records = 0
    malformed_non_dict = 0
    missing_report_id = 0
    missing_patient_block = 0
    missing_drugs_list = 0
    missing_reactions_list = 0

    all_report_ids: list[str] = []
    within_cohort_dup_counts: dict[str, int] = {}
    receive_dates: list[str] = []

    valid_dict_records = 0
    missing_age = 0
    missing_sex_null = 0
    sex_unknown_code = 0
    missing_weight = 0

    serious_missing = 0
    serious_yes = 0
    serious_no = 0
    flag_missing_counts: dict[str, int] = {flag: 0 for flag in SERIOUSNESS_FLAGS}
    flag_positive_counts: dict[str, int] = {flag: 0 for flag in SERIOUSNESS_FLAGS}

    raw_drug_counter: Counter[str] = Counter()
    reaction_counter: Counter[str] = Counter()

    for cohort_name, records in records_by_cohort.items():
        per_cohort_counts[cohort_name] = len(records)
        cohort_ids: list[str] = []

        for rec in records:
            total_records += 1
            if not isinstance(rec, dict):
                malformed_non_dict += 1
                continue

            valid_dict_records += 1

            report_id = rec.get("safetyreportid")
            if _is_missing(report_id):
                missing_report_id += 1
            else:
                clean_id = str(report_id).strip()
                all_report_ids.append(clean_id)
                cohort_ids.append(clean_id)

            rdate = rec.get("receivedate")
            if not _is_missing(rdate):
                receive_dates.append(str(rdate).strip())

            # Top-level seriousness flag ("1" = serious, "2" = non-serious)
            serious_val = rec.get("serious")
            if _is_missing(serious_val):
                serious_missing += 1
            elif str(serious_val).strip() == "1":
                serious_yes += 1
            elif str(serious_val).strip() == "2":
                serious_no += 1

            # Specific seriousness outcome flags (sparse binary in FAERS)
            for flag in SERIOUSNESS_FLAGS:
                val = rec.get(flag)
                if _is_missing(val):
                    flag_missing_counts[flag] += 1
                elif str(val).strip() == "1":
                    flag_positive_counts[flag] += 1

            patient = rec.get("patient")
            if not isinstance(patient, dict):
                missing_patient_block += 1
                missing_age += 1
                missing_sex_null += 1
                missing_weight += 1
                missing_drugs_list += 1
                missing_reactions_list += 1
                continue

            if _is_missing(patient.get("patientonsetage")):
                missing_age += 1

            sex_val = patient.get("patientsex")
            if _is_missing(sex_val):
                missing_sex_null += 1
            elif str(sex_val).strip() == "0":
                sex_unknown_code += 1

            if _is_missing(patient.get("patientweight")):
                missing_weight += 1

            drugs = patient.get("drug")
            if not isinstance(drugs, list) or len(drugs) == 0:
                missing_drugs_list += 1
            else:
                for drug in drugs:
                    if isinstance(drug, dict) and not _is_missing(drug.get("medicinalproduct")):
                        raw_name = str(drug["medicinalproduct"]).strip()
                        raw_drug_counter[raw_name] += 1

            reactions = patient.get("reaction")
            if not isinstance(reactions, list) or len(reactions) == 0:
                missing_reactions_list += 1
            else:
                for reaction in reactions:
                    if isinstance(reaction, dict) and not _is_missing(reaction.get("reactionmeddrapt")):
                        term = str(reaction["reactionmeddrapt"]).strip()
                        reaction_counter[term] += 1

        cohort_id_sets[cohort_name] = set(cohort_ids)
        within_cohort_dup_counts[cohort_name] = len(cohort_ids) - len(set(cohort_ids))

    id_counts = Counter(all_report_ids)
    unique_ids = len(id_counts)
    duplicate_occurrences = len(all_report_ids) - unique_ids
    distinct_duplicated_ids = sum(1 for count in id_counts.values() if count > 1)

    cohort_names = list(cohort_id_sets.keys())
    cross_cohort_overlap = 0
    if len(cohort_names) >= 2:
        # Count IDs appearing in more than one cohort
        cohort_membership: Counter[str] = Counter()
        for id_set in cohort_id_sets.values():
            for rid in id_set:
                cohort_membership[rid] += 1
        cross_cohort_overlap = sum(1 for c in cohort_membership.values() if c > 1)

    effective_missing_sex = missing_sex_null + sex_unknown_code

    seriousness_breakdown: dict[str, dict[str, Any]] = {}
    for flag in SERIOUSNESS_FLAGS:
        seriousness_breakdown[flag] = {
            "missing_count": flag_missing_counts[flag],
            "missing_pct": _pct(flag_missing_counts[flag], valid_dict_records),
            "flagged_yes_count": flag_positive_counts[flag],
            "flagged_yes_pct": _pct(flag_positive_counts[flag], valid_dict_records),
        }

    return {
        "audited_at_utc": datetime.now(timezone.utc).isoformat(),
        "total_records": total_records,
        "valid_dict_records": valid_dict_records,
        "per_cohort_counts": per_cohort_counts,
        "date_range": {
            "min_receivedate": min(receive_dates) if receive_dates else None,
            "max_receivedate": max(receive_dates) if receive_dates else None,
        },
        "malformed_records": {
            "non_dict_entries": malformed_non_dict,
            "missing_safetyreportid": missing_report_id,
            "missing_patient_block": missing_patient_block,
            "missing_or_empty_drugs": missing_drugs_list,
            "missing_or_empty_reactions": missing_reactions_list,
        },
        "duplicates": {
            "total_valid_ids": len(all_report_ids),
            "unique_safetyreportids": unique_ids,
            "duplicate_occurrences": duplicate_occurrences,
            "distinct_duplicated_ids": distinct_duplicated_ids,
            "within_cohort_duplicates": within_cohort_dup_counts,
            "cross_cohort_overlap_ids": cross_cohort_overlap,
        },
        "missingness": {
            "patient_age": {
                "missing_count": missing_age,
                "missing_pct": _pct(missing_age, valid_dict_records),
            },
            "patient_sex": {
                "missing_null_count": missing_sex_null,
                "missing_null_pct": _pct(missing_sex_null, valid_dict_records),
                "unknown_code_0_count": sex_unknown_code,
                "unknown_code_0_pct": _pct(sex_unknown_code, valid_dict_records),
                "effective_unspecified_count": effective_missing_sex,
                "effective_unspecified_pct": _pct(effective_missing_sex, valid_dict_records),
            },
            "patient_weight": {
                "missing_count": missing_weight,
                "missing_pct": _pct(missing_weight, valid_dict_records),
            },
            "serious_overall": {
                "missing_count": serious_missing,
                "missing_pct": _pct(serious_missing, valid_dict_records),
                "serious_yes_count": serious_yes,
                "serious_yes_pct": _pct(serious_yes, valid_dict_records),
                "serious_no_count": serious_no,
                "serious_no_pct": _pct(serious_no, valid_dict_records),
            },
            "seriousness_outcome_flags": seriousness_breakdown,
        },
        "top_raw_drug_names": [
            {"drug_name": name, "mentions": count}
            for name, count in raw_drug_counter.most_common(top_n)
        ],
        "top_meddra_reactions": [
            {"reaction_term": term, "mentions": count}
            for term, count in reaction_counter.most_common(top_n)
        ],
    }


def format_qc_report(summary: dict[str, Any]) -> str:
    """Render a plain-English Data Quality report from an audit summary dictionary."""
    lines: list[str] = []
    sep = "=" * 74
    sub = "-" * 74

    lines.append(sep)
    lines.append("FAERS PHASE 1 DATA QUALITY (QC) AUDIT REPORT")
    lines.append(sep)
    lines.append(f"Total raw records audited : {summary['total_records']}")
    for cohort, count in summary["per_cohort_counts"].items():
        lines.append(f"  - Cohort '{cohort}': {count} records")

    dr = summary["date_range"]
    lines.append(
        f"Receive date span         : {dr['min_receivedate']} -> {dr['max_receivedate']}"
    )

    lines.append(sub)
    lines.append("1. STRUCTURAL INTEGRITY & MALFORMED RECORDS")
    mal = summary["malformed_records"]
    lines.append(f"  - Non-dict / corrupt entries     : {mal['non_dict_entries']}")
    lines.append(f"  - Missing safetyreportid         : {mal['missing_safetyreportid']}")
    lines.append(f"  - Missing patient block          : {mal['missing_patient_block']}")
    lines.append(f"  - Missing or empty drug list     : {mal['missing_or_empty_drugs']}")
    lines.append(f"  - Missing or empty reaction list : {mal['missing_or_empty_reactions']}")

    lines.append(sub)
    lines.append("2. DUPLICATE safetyreportid AUDIT")
    dup = summary["duplicates"]
    lines.append(f"  - Total valid safetyreportids    : {dup['total_valid_ids']}")
    lines.append(f"  - Unique safetyreportids         : {dup['unique_safetyreportids']}")
    lines.append(f"  - Duplicate occurrences          : {dup['duplicate_occurrences']}")
    lines.append(f"  - Distinct IDs appearing >1 time : {dup['distinct_duplicated_ids']}")
    lines.append(f"  - Cross-cohort overlapping IDs   : {dup['cross_cohort_overlap_ids']}")
    for cohort, wdup in dup["within_cohort_duplicates"].items():
        lines.append(f"    * Within '{cohort}' duplicates : {wdup}")

    lines.append(sub)
    lines.append("3. PATIENT DEMOGRAPHICS & SERIOUSNESS MISSINGNESS")
    miss = summary["missingness"]
    age = miss["patient_age"]
    sex = miss["patient_sex"]
    wt = miss["patient_weight"]
    ser = miss["serious_overall"]
    lines.append(
        f"  - Patient Age missing            : {age['missing_count']} ({age['missing_pct']}%)"
    )
    lines.append(
        f"  - Patient Sex missing (null)     : {sex['missing_null_count']} ({sex['missing_null_pct']}%)"
    )
    lines.append(
        f"  - Patient Sex coded '0' (Unknown): {sex['unknown_code_0_count']} ({sex['unknown_code_0_pct']}%)"
    )
    lines.append(
        f"  - Patient Sex total unspecified  : {sex['effective_unspecified_count']} ({sex['effective_unspecified_pct']}%)"
    )
    lines.append(
        f"  - Patient Weight missing         : {wt['missing_count']} ({wt['missing_pct']}%)"
    )
    lines.append(
        f"  - Serious flag ('serious') miss. : {ser['missing_count']} ({ser['missing_pct']}%) "
        f"[Yes={ser['serious_yes_count']} ({ser['serious_yes_pct']}%), "
        f"No={ser['serious_no_count']} ({ser['serious_no_pct']}%)]"
    )
    lines.append("  - Specific seriousness outcome flags (coded '1'=Yes, '2'=No, or absent):")
    for flag, stats in miss["seriousness_outcome_flags"].items():
        lines.append(
            f"      {flag:<28}: missing/absent={stats['missing_count']:<4} "
            f"({stats['missing_pct']:>6.2f}%) | flagged '1'={stats['flagged_yes_count']:<4} "
            f"({stats['flagged_yes_pct']:>6.2f}%)"
        )

    lines.append(sub)
    lines.append("4. MOST FREQUENT RAW DRUG NAMES (medicinalproduct)")
    for idx, item in enumerate(summary["top_raw_drug_names"], start=1):
        lines.append(f"  {idx:>2}. {item['drug_name']:<40} ({item['mentions']} mentions)")

    lines.append(sub)
    lines.append("5. MOST FREQUENT MedDRA REACTION TERMS (reactionmeddrapt)")
    for idx, item in enumerate(summary["top_meddra_reactions"], start=1):
        lines.append(f"  {idx:>2}. {item['reaction_term']:<40} ({item['mentions']} mentions)")

    lines.append(sep)
    lines.append(
        "CLINICAL DISCLAIMER: FAERS is a spontaneous reporting database. Raw counts"
    )
    lines.append(
        "reflect reporting frequency, not incidence rates or proven drug causation."
    )
    lines.append(sep)
    return "\n".join(lines)


def save_qc_summary(summary: dict[str, Any], output_path: Path = QC_SUMMARY_FILE) -> None:
    """Persist the structured QC audit summary as JSON."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the QC audit script."""
    parser = argparse.ArgumentParser(
        description="Run Data Quality (QC) audit on cached raw FAERS JSON files."
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=15,
        help="Number of top raw drug names and MedDRA reactions to display (default: 15).",
    )
    return parser.parse_args()


def main() -> None:
    """Entry point for Phase 1 Data Quality audit."""
    args = parse_args()
    glp1_name, glp1_records = load_cached_cohort(GLP1_CACHE_FILE)
    bg_name, bg_records = load_cached_cohort(BACKGROUND_CACHE_FILE)

    summary = audit_records(
        {glp1_name: glp1_records, bg_name: bg_records},
        top_n=args.top_n,
    )
    save_qc_summary(summary, QC_SUMMARY_FILE)
    print(format_qc_report(summary))
    print(f"\nStructured QC summary saved to: {QC_SUMMARY_FILE}")


if __name__ == "__main__":
    main()
