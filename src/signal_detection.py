"""Phase 3 Biostatistics Signal Detection Engine for openFDA FAERS data.

Computes case-level 2x2 contingency tables for every (target GLP-1 drug,
MedDRA Preferred Term) pair in ``data/faers.db``, calculates Reporting Odds
Ratios (ROR) with 95% Woolf confidence intervals (using Haldane-Anscombe +0.5
continuity correction on zero cells), selects Fisher's Exact or Yates-corrected
Chi-Square p-values based on Cochran's expected-count rule, and applies
Benjamini-Hochberg False Discovery Rate (FDR) correction.

CLINICAL DISCLAIMER:
    FAERS is a spontaneous reporting system. Detected signals represent
    statistical reporting disproportionality, NOT proven causation or true
    clinical incidence rates.
"""

from __future__ import annotations

import argparse
import math
import sqlite3
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact, norm
from statsmodels.stats.multitest import multipletests

from src.fetch_faers import PROJECT_ROOT
from src.load_db import DEFAULT_DB_PATH

PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
SIGNALS_CSV_PATH = PROCESSED_DIR / "signal_detection_results.csv"
Z_95 = float(norm.ppf(0.975))  # ~1.959964 for two-sided 95% CI


def compute_ror_and_ci(
    a: int,
    b: int,
    c: int,
    d: int,
    z_value: float = Z_95,
) -> dict[str, Any]:
    """Compute Reporting Odds Ratio (ROR) and 95% Woolf Confidence Interval.

    Applies the Haldane-Anscombe continuity correction (+0.5 to all four cells)
    whenever any cell in the 2x2 table is zero, preventing division-by-zero and
    undefined ``log(0)`` errors.

    Args:
        a: Reports with target drug AND target adverse event.
        b: Reports with target drug AND NOT target adverse event.
        c: Reports with NOT target drug AND target adverse event.
        d: Reports with NOT target drug AND NOT target adverse event.
        z_value: Critical normal value (default: 1.96 for 95% CI).

    Returns:
        Dictionary with ``ror``, ``ror_ci_lower``, ``ror_ci_upper``,
        ``log_ror_se``, and ``haldane_correction_applied``.
    """
    if min(a, b, c, d) < 0:
        raise ValueError(f"Contingency table cells must be non-negative: {(a, b, c, d)}")

    haldane_applied = any(cell == 0 for cell in (a, b, c, d))
    if haldane_applied:
        a_eff, b_eff, c_eff, d_eff = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a_eff, b_eff, c_eff, d_eff = float(a), float(b), float(c), float(d)

    ror = (a_eff * d_eff) / (b_eff * c_eff)
    log_ror = math.log(ror)
    se = math.sqrt((1.0 / a_eff) + (1.0 / b_eff) + (1.0 / c_eff) + (1.0 / d_eff))

    ci_lower = math.exp(log_ror - z_value * se)
    ci_upper = math.exp(log_ror + z_value * se)

    return {
        "ror": round(ror, 4),
        "ror_ci_lower": round(ci_lower, 4),
        "ror_ci_upper": round(ci_upper, 4),
        "log_ror_se": round(se, 4),
        "haldane_correction_applied": haldane_applied,
    }


def compute_hypothesis_test(a: int, b: int, c: int, d: int) -> tuple[float, str]:
    """Compute a two-sided p-value using Fisher's Exact or Chi-Square test.

    Follows Cochran's rule on the raw (uncorrected) integer 2x2 table:
      - If any expected cell count is < 5 (or any observed cell is 0), uses
        two-sided Fisher's Exact Test.
      - Otherwise uses Pearson's Chi-Square test with Yates' continuity correction.

    Returns:
        Tuple of ``(p_value, test_used)``.
    """
    table = np.array([[a, b], [c, d]], dtype=int)

    # Degenerate zero-margin table (e.g., all rows or columns are zero)
    if table.sum() == 0 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
        return 1.0, "fishers_exact"

    _, chi2_p, _, expected = chi2_contingency(table, correction=True)
    if np.any(expected < 5.0) or np.any(table == 0):
        _, fisher_p = fisher_exact(table, alternative="two-sided")
        return float(fisher_p), "fishers_exact"

    return float(chi2_p), "chi_square"


def apply_fdr_correction(
    df: pd.DataFrame,
    alpha: float = 0.05,
    min_reports: int = 3,
) -> pd.DataFrame:
    """Apply Benjamini-Hochberg FDR correction and classify pharmacovigilance signals.

    A drug-event pair is flagged ``is_signal = True`` when:
      1. ``a >= min_reports`` (sufficient case volume)
      2. ``ror_ci_lower > 1.0`` (95% CI strictly above null odds of 1.0)
      3. ``fdr_q_value < alpha`` (significant after multiple-testing control)
    """
    result = df.copy()
    if result.empty:
        result["fdr_q_value"] = pd.Series(dtype=float)
        result["is_signal"] = pd.Series(dtype=bool)
        return result

    _, q_values, _, _ = multipletests(
        result["p_value"].to_numpy(dtype=float),
        alpha=alpha,
        method="fdr_bh",
    )
    result["fdr_q_value"] = np.round(q_values, 6)
    result["is_signal"] = (
        (result["a"] >= min_reports)
        & (result["ror_ci_lower"] > 1.0)
        & (result["fdr_q_value"] < alpha)
    )
    return result.sort_values(
        by=["is_signal", "fdr_q_value", "ror", "a"],
        ascending=[False, True, False, False],
    ).reset_index(drop=True)


def load_case_sets_from_db(
    db_path: Path = DEFAULT_DB_PATH,
) -> tuple[set[str], dict[str, set[str]], dict[str, set[str]]]:
    """Load unique case IDs per target GLP-1 drug and per MedDRA reaction from SQLite.

    Using sets of ``safetyreportid`` ensures each patient report is counted
    at most once per drug and once per reaction, even if a report lists multiple
    dosing rows for the same drug.

    Returns:
        Tuple of ``(all_report_ids, drug_to_report_ids, reaction_to_report_ids)``.
    """
    if not db_path.exists():
        raise FileNotFoundError(
            f"SQLite database not found at {db_path}. Run `python -m src.load_db` first."
        )

    conn = sqlite3.connect(db_path)
    try:
        cur = conn.cursor()

        cur.execute("SELECT safetyreportid FROM reports")
        all_reports: set[str] = {row[0] for row in cur.fetchall()}

        cur.execute(
            """
            SELECT DISTINCT generic_name, safetyreportid
            FROM drugs
            WHERE is_target_glp1 = 1
            """
        )
        drug_to_reports: dict[str, set[str]] = {}
        for generic_name, report_id in cur.fetchall():
            drug_to_reports.setdefault(generic_name, set()).add(report_id)

        cur.execute("SELECT DISTINCT meddra_pt, safetyreportid FROM reactions")
        reaction_to_reports: dict[str, set[str]] = {}
        for meddra_pt, report_id in cur.fetchall():
            reaction_to_reports.setdefault(meddra_pt, set()).add(report_id)
    finally:
        conn.close()

    return all_reports, drug_to_reports, reaction_to_reports


def detect_signals(
    db_path: Path = DEFAULT_DB_PATH,
    min_reports: int = 3,
    alpha: float = 0.05,
) -> pd.DataFrame:
    """Run full disproportionality signal detection across all target GLP-1 drugs.

    Args:
        db_path: Path to the Phase 2 3NF SQLite database.
        min_reports: Minimum co-occurring cases (``a``) required to test a
            ``(drug, reaction)`` pair.
        alpha: Benjamini-Hochberg FDR significance threshold (default: 0.05).

    Returns:
        DataFrame with 2x2 counts, ROR, 95% CI, raw p-value, FDR q-value,
        test method, Haldane flag, and ``is_signal`` classification.
    """
    all_reports, drug_to_reports, reaction_to_reports = load_case_sets_from_db(db_path)
    total_n = len(all_reports)
    rows: list[dict[str, Any]] = []

    for drug_name in sorted(drug_to_reports.keys()):
        drug_cases = drug_to_reports[drug_name]
        drug_total = len(drug_cases)

        for reaction_term, reaction_cases in reaction_to_reports.items():
            a = len(drug_cases & reaction_cases)
            if a < min_reports:
                continue

            b = drug_total - a
            c = len(reaction_cases) - a
            d = total_n - (a + b + c)

            ror_stats = compute_ror_and_ci(a, b, c, d)
            p_val, test_used = compute_hypothesis_test(a, b, c, d)

            rows.append(
                {
                    "drug_name": drug_name,
                    "meddra_pt": reaction_term,
                    "a": a,
                    "b": b,
                    "c": c,
                    "d": d,
                    "total_reports_n": total_n,
                    "ror": ror_stats["ror"],
                    "ror_ci_lower": ror_stats["ror_ci_lower"],
                    "ror_ci_upper": ror_stats["ror_ci_upper"],
                    "log_ror_se": ror_stats["log_ror_se"],
                    "haldane_correction_applied": ror_stats["haldane_correction_applied"],
                    "test_used": test_used,
                    "p_value": round(p_val, 6),
                }
            )

    if not rows:
        empty_cols = [
            "drug_name",
            "meddra_pt",
            "a",
            "b",
            "c",
            "d",
            "total_reports_n",
            "ror",
            "ror_ci_lower",
            "ror_ci_upper",
            "log_ror_se",
            "haldane_correction_applied",
            "test_used",
            "p_value",
        ]
        return apply_fdr_correction(pd.DataFrame(columns=empty_cols), alpha=alpha, min_reports=min_reports)

    df = pd.DataFrame(rows)
    return apply_fdr_correction(df, alpha=alpha, min_reports=min_reports)


def print_signal_summary(df: pd.DataFrame, top_n: int = 15) -> None:
    """Print a plain-English summary of Phase 3 signal detection results."""
    print("=" * 84)
    print("PHASE 3 BIOSTATISTICS SIGNAL DETECTION SUMMARY (ROR + FDR)")
    print("=" * 84)
    total_pairs = len(df)
    sig_df = df[df["is_signal"]] if not df.empty else df
    haldane_count = int(df["haldane_correction_applied"].sum()) if not df.empty else 0
    fisher_count = int((df["test_used"] == "fishers_exact").sum()) if not df.empty else 0
    chi2_count = int((df["test_used"] == "chi_square").sum()) if not df.empty else 0

    print(f"  Drug-event pairs tested (a >= min) : {total_pairs}")
    print(f"  Significant signals (FDR < 0.05)   : {len(sig_df)}")
    print(f"  Haldane-Anscombe (+0.5) applied    : {haldane_count} pairs")
    print(f"  Test breakdown                     : Fisher's Exact={fisher_count}, Chi-Square={chi2_count}")
    print("-" * 84)

    display_df = df.head(top_n)
    if display_df.empty:
        print("  No drug-event pairs met the minimum case threshold.")
    else:
        header = (
            f"{'Drug':<13} | {'MedDRA Reaction':<28} | {'a':>3} | "
            f"{'ROR (95% CI)':<21} | {'FDR q':>8} | {'Sig'}"
        )
        print(header)
        print("-" * 84)
        for _, row in display_df.iterrows():
            ci_str = f"{row['ror']:.2f} ({row['ror_ci_lower']:.2f}-{row['ror_ci_upper']:.2f})"
            sig_str = "YES" if row["is_signal"] else "no"
            print(
                f"{row['drug_name']:<13} | {str(row['meddra_pt'])[:28]:<28} | "
                f"{int(row['a']):>3} | {ci_str:<21} | {row['fdr_q_value']:>8.5f} | {sig_str}"
            )

    print("=" * 84)
    print(
        "CLINICAL DISCLAIMER: FAERS disproportionality signals (ROR) indicate statistical"
    )
    print(
        "reporting imbalance, NOT proven causation or true clinical incidence rates."
    )
    print("=" * 84)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for Phase 3 signal detection."""
    parser = argparse.ArgumentParser(
        description="Run disproportionality signal detection (ROR + FDR) on data/faers.db."
    )
    parser.add_argument(
        "--db-path",
        type=Path,
        default=DEFAULT_DB_PATH,
        help="Path to SQLite database (default: data/faers.db).",
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=SIGNALS_CSV_PATH,
        help="Output CSV path (default: data/processed/signal_detection_results.csv).",
    )
    parser.add_argument(
        "--min-reports",
        type=int,
        default=3,
        help="Minimum co-occurring cases (a) required per drug-event pair (default: 3).",
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        help="Benjamini-Hochberg FDR alpha threshold (default: 0.05).",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=15,
        help="Number of top rows to display in console summary (default: 15).",
    )
    return parser.parse_args()


def main() -> None:
    """Entry point for Phase 3 biostatistics signal detection."""
    args = parse_args()
    results_df = detect_signals(
        db_path=args.db_path,
        min_reports=args.min_reports,
        alpha=args.alpha,
    )
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    results_df.to_csv(args.output_csv, index=False)
    print_signal_summary(results_df, top_n=args.top_n)
    print(f"\nSignal detection results saved to: {args.output_csv}")


if __name__ == "__main__":
    main()
