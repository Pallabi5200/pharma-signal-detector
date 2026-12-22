"""openFDA FAERS Drug Adverse Event API ingestion module with local JSON caching.

Fetches a targeted cohort of GLP-1 receptor agonist adverse event reports
(semaglutide, liraglutide, tirzepatide, dulaglutide) alongside a general
background sample of recent FAERS reports for disproportionality analysis.
"""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

OPENFDA_ENDPOINT = "https://api.fda.gov/drug/event.json"
TARGET_GLP1_DRUGS: tuple[str, ...] = (
    "SEMAGLUTIDE",
    "LIRAGLUTIDE",
    "TIRZEPATIDE",
    "DULAGLUTIDE",
)
DEFAULT_DATE_START = "20240101"
DEFAULT_DATE_END = "20261231"

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DATA_DIR = PROJECT_ROOT / "data" / "raw"
GLP1_CACHE_FILE = RAW_DATA_DIR / "faers_glp1_raw.json"
BACKGROUND_CACHE_FILE = RAW_DATA_DIR / "faers_background_raw.json"


def build_glp1_search_query(
    drugs: tuple[str, ...] = TARGET_GLP1_DRUGS,
    date_start: str = DEFAULT_DATE_START,
    date_end: str = DEFAULT_DATE_END,
) -> str:
    """Build an openFDA search query for target GLP-1 generic names within a date window.

    Uses ``patient.drug.openfda.generic_name`` so brand-name reports (e.g., Ozempic,
    Wegovy, Mounjaro, Trulicity, Saxenda) are captured via openFDA's SPL/UNII enrichment.
    """
    drug_clauses = " OR ".join(
        f'patient.drug.openfda.generic_name:"{drug}"' for drug in drugs
    )
    return f"({drug_clauses}) AND receivedate:[{date_start} TO {date_end}]"


def build_background_search_query(
    date_start: str = DEFAULT_DATE_START,
    date_end: str = DEFAULT_DATE_END,
) -> str:
    """Build an openFDA search query for a general FAERS background sample."""
    return f"receivedate:[{date_start} TO {date_end}]"


def fetch_paginated_events(
    search_query: str,
    target_count: int = 500,
    page_size: int = 100,
    delay_seconds: float = 0.35,
    max_retries: int = 3,
    session: requests.Session | None = None,
) -> list[dict[str, Any]]:
    """Fetch adverse event records from openFDA with pagination, retries, and rate-limiting.

    Args:
        search_query: Lucene-style openFDA ``search`` parameter.
        target_count: Total number of records to retrieve.
        page_size: Number of records per API call (max 1000 per openFDA docs).
        delay_seconds: Polite pause between consecutive requests.
        max_retries: Maximum retry attempts on transient HTTP errors (429/5xx).
        session: Optional ``requests.Session`` for connection pooling or testing.

    Returns:
        List of raw FAERS event dictionaries.
    """
    if target_count <= 0:
        return []

    http = session or requests.Session()
    results: list[dict[str, Any]] = []
    skip = 0

    while len(results) < target_count:
        batch_limit = min(page_size, target_count - len(results))
        params: dict[str, Any] = {
            "search": search_query,
            "sort": "receivedate:desc",
            "limit": batch_limit,
            "skip": skip,
        }

        payload = _request_with_retry(
            http=http,
            url=OPENFDA_ENDPOINT,
            params=params,
            max_retries=max_retries,
        )
        batch = payload.get("results", [])
        if not batch:
            break

        results.extend(batch)
        skip += len(batch)

        if len(batch) < batch_limit:
            break

        if len(results) < target_count and delay_seconds > 0:
            time.sleep(delay_seconds)

    return results[:target_count]


def _request_with_retry(
    http: requests.Session,
    url: str,
    params: dict[str, Any],
    max_retries: int = 3,
) -> dict[str, Any]:
    """Execute a GET request with exponential backoff for rate-limit/server errors."""
    last_error: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            response = http.get(url, params=params, timeout=30)
            if response.status_code == 404:
                return {"results": []}
            if response.status_code in {429, 500, 502, 503, 504}:
                wait = 1.5**attempt
                time.sleep(wait)
                continue
            response.raise_for_status()
            return response.json()
        except requests.RequestException as exc:
            last_error = exc
            if attempt < max_retries:
                time.sleep(1.5**attempt)
            else:
                raise RuntimeError(
                    f"openFDA API request failed after {max_retries} attempts: {exc}"
                ) from exc

    raise RuntimeError(f"openFDA API request failed: {last_error}")


def load_or_fetch_cohort(
    cohort_name: str,
    search_query: str,
    cache_path: Path,
    target_count: int = 500,
    page_size: int = 100,
    delay_seconds: float = 0.35,
    force_refresh: bool = False,
) -> dict[str, Any]:
    """Load a cohort from local JSON cache or fetch fresh data from openFDA.

    Args:
        cohort_name: Logical cohort label (e.g., ``"glp1"`` or ``"background"``).
        search_query: openFDA search string.
        cache_path: Local path for the cached JSON artifact.
        target_count: Desired record count when fetching.
        page_size: Records per API call.
        delay_seconds: Pause between API calls.
        force_refresh: If True, bypass local cache and re-query openFDA.

    Returns:
        Dictionary containing cache metadata and ``results`` list.
    """
    if cache_path.exists() and not force_refresh:
        with cache_path.open("r", encoding="utf-8") as fh:
            cached = json.load(fh)
        cached["source"] = "cache"
        return cached

    records = fetch_paginated_events(
        search_query=search_query,
        target_count=target_count,
        page_size=page_size,
        delay_seconds=delay_seconds,
    )

    payload: dict[str, Any] = {
        "cohort": cohort_name,
        "fetched_at_utc": datetime.now(timezone.utc).isoformat(),
        "endpoint": OPENFDA_ENDPOINT,
        "query": search_query,
        "record_count": len(records),
        "results": records,
    }

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with cache_path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    payload["source"] = "api"
    return payload


def summarize_ingestion(cohorts: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute a concise ingestion summary across all fetched cohorts."""
    all_ids: list[str] = []
    all_dates: list[str] = []
    per_cohort: list[dict[str, Any]] = []

    for cohort in cohorts:
        results = cohort.get("results", [])
        cohort_ids = [
            str(r["safetyreportid"]).strip()
            for r in results
            if isinstance(r, dict) and r.get("safetyreportid") is not None
        ]
        cohort_dates = [
            str(r["receivedate"]).strip()
            for r in results
            if isinstance(r, dict) and r.get("receivedate")
        ]
        all_ids.extend(cohort_ids)
        all_dates.extend(cohort_dates)
        per_cohort.append(
            {
                "cohort": cohort.get("cohort", "unknown"),
                "source": cohort.get("source", "unknown"),
                "record_count": len(results),
                "unique_report_ids": len(set(cohort_ids)),
                "min_receivedate": min(cohort_dates) if cohort_dates else None,
                "max_receivedate": max(cohort_dates) if cohort_dates else None,
            }
        )

    return {
        "total_records": sum(c["record_count"] for c in per_cohort),
        "unique_safetyreportids": len(set(all_ids)),
        "min_receivedate": min(all_dates) if all_dates else None,
        "max_receivedate": max(all_dates) if all_dates else None,
        "cohorts": per_cohort,
    }


def print_ingestion_summary(summary: dict[str, Any]) -> None:
    """Print a human-readable ingestion summary to stdout."""
    print("=" * 68)
    print("openFDA FAERS INGESTION SUMMARY")
    print("=" * 68)
    for c in summary["cohorts"]:
        date_span = (
            f"{c['min_receivedate']} -> {c['max_receivedate']}"
            if c["min_receivedate"]
            else "N/A"
        )
        print(
            f"  [{c['cohort']:<10}] records={c['record_count']:<5} | "
            f"unique_ids={c['unique_report_ids']:<5} | "
            f"dates={date_span} | source={c['source']}"
        )
    print("-" * 68)
    overall_span = (
        f"{summary['min_receivedate']} -> {summary['max_receivedate']}"
        if summary["min_receivedate"]
        else "N/A"
    )
    print(f"  Total records fetched   : {summary['total_records']}")
    print(f"  Unique safetyreportids  : {summary['unique_safetyreportids']}")
    print(f"  Overall receivedate span: {overall_span}")
    print("=" * 68)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for FAERS ingestion."""
    parser = argparse.ArgumentParser(
        description="Fetch and locally cache openFDA FAERS adverse event reports."
    )
    parser.add_argument(
        "--glp1-limit",
        type=int,
        default=500,
        help="Number of GLP-1 cohort reports to fetch (default: 500).",
    )
    parser.add_argument(
        "--background-limit",
        type=int,
        default=500,
        help="Number of general FAERS background reports to fetch (default: 500).",
    )
    parser.add_argument(
        "--page-size",
        type=int,
        default=100,
        help="Records per API request (default: 100).",
    )
    parser.add_argument(
        "--delay",
        type=float,
        default=0.35,
        help="Delay in seconds between paginated API calls (default: 0.35).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Ignore local cache and re-fetch from openFDA.",
    )
    return parser.parse_args()


def main() -> None:
    """Entry point for Phase 1 openFDA FAERS data ingestion."""
    args = parse_args()

    glp1_query = build_glp1_search_query()
    bg_query = build_background_search_query()

    glp1_cohort = load_or_fetch_cohort(
        cohort_name="glp1",
        search_query=glp1_query,
        cache_path=GLP1_CACHE_FILE,
        target_count=args.glp1_limit,
        page_size=args.page_size,
        delay_seconds=args.delay,
        force_refresh=args.force,
    )
    bg_cohort = load_or_fetch_cohort(
        cohort_name="background",
        search_query=bg_query,
        cache_path=BACKGROUND_CACHE_FILE,
        target_count=args.background_limit,
        page_size=args.page_size,
        delay_seconds=args.delay,
        force_refresh=args.force,
    )

    summary = summarize_ingestion([glp1_cohort, bg_cohort])
    print_ingestion_summary(summary)


if __name__ == "__main__":
    main()
