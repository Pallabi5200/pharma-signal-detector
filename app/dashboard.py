"""Phase 4 Interactive Pharmacovigilance Dashboard (Streamlit + Plotly).

Two-tab application:
  - Tab 1: Data Quality & Reporting Trends (QC missingness, audit log, serious
    outcome rates, and quarterly reporting trends).
  - Tab 2: Interactive Safety Signal Explorer (Volcano plot of log2(ROR) vs.
    -log10(FDR q-value), Forest plot with 95% CIs, filterable table, and
    downloadable Safety Signal Brief in Markdown & CSV).

Run from the project root:
    streamlit run app/dashboard.py
"""

from __future__ import annotations

import json
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.load_db import DEFAULT_DB_PATH, run_analytics_queries
from src.qc_audit import QC_SUMMARY_FILE
from src.signal_detection import SIGNALS_CSV_PATH

CLINICAL_DISCLAIMER = (
    "FAERS is a spontaneous reporting database subject to reporting bias, "
    "duplicate submissions, and missing clinical denominators. Detected signals "
    "(ROR, 95% CI, BH-FDR) indicate statistical reporting disproportionality, "
    "NOT proven drug causation or true clinical incidence rates."
)


def load_signals_dataframe(csv_path: Path = SIGNALS_CSV_PATH) -> pd.DataFrame:
    """Load precomputed Phase 3 signal detection results from CSV."""
    if not csv_path.exists():
        return pd.DataFrame()
    df = pd.read_csv(csv_path)
    if "is_signal" in df.columns:
        df["is_signal"] = df["is_signal"].astype(bool)
    if "haldane_correction_applied" in df.columns:
        df["haldane_correction_applied"] = df["haldane_correction_applied"].astype(bool)
    return df


def load_qc_summary(json_path: Path = QC_SUMMARY_FILE) -> dict[str, Any]:
    """Load the Phase 1 structured QC audit summary JSON if available."""
    if not json_path.exists():
        return {}
    with json_path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def load_qc_audit_log_from_db(db_path: Path = DEFAULT_DB_PATH) -> pd.DataFrame:
    """Load the Phase 2 ``qc_audit_log`` table from SQLite if present."""
    if not db_path.exists():
        return pd.DataFrame()
    conn = sqlite3.connect(db_path)
    try:
        return pd.read_sql_query(
            """
            SELECT stage, issue_type, affected_count, details, run_timestamp_utc
            FROM qc_audit_log
            ORDER BY audit_id ASC
            """,
            conn,
        )
    finally:
        conn.close()


def prepare_volcano_data(df: pd.DataFrame, min_q_floor: float = 1e-10) -> pd.DataFrame:
    """Add ``log2_ror`` and ``neg_log10_fdr`` columns safely for Volcano plotting.

    Clamps ``fdr_q_value`` at ``min_q_floor`` (default ``1e-10``) so exact zero
    q-values plot cleanly at ``y = 10`` instead of ``infinity``.
    """
    out = df.copy()
    if out.empty:
        out["log2_ror"] = pd.Series(dtype=float)
        out["neg_log10_fdr"] = pd.Series(dtype=float)
        out["signal_status"] = pd.Series(dtype=str)
        return out

    safe_ror = np.clip(out["ror"].to_numpy(dtype=float), 1e-6, None)
    safe_q = np.clip(out["fdr_q_value"].to_numpy(dtype=float), min_q_floor, 1.0)
    out["log2_ror"] = np.round(np.log2(safe_ror), 4)
    out["neg_log10_fdr"] = np.round(-np.log10(safe_q), 4)
    out["signal_status"] = np.where(
        out["is_signal"], "Significant Signal", "Not Significant"
    )
    return out


def build_volcano_figure(df: pd.DataFrame, alpha: float = 0.05) -> go.Figure:
    """Create an interactive Plotly Volcano Plot of log2(ROR) vs. -log10(FDR q-value)."""
    plot_df = prepare_volcano_data(df)
    if plot_df.empty:
        fig = go.Figure()
        fig.update_layout(title="No drug-event pairs match the current filters.")
        return fig

    fig = px.scatter(
        plot_df,
        x="log2_ror",
        y="neg_log10_fdr",
        size="a",
        color="drug_name",
        symbol="signal_status",
        hover_name="meddra_pt",
        hover_data={
            "drug_name": True,
            "a": True,
            "ror": ":.2f",
            "ror_ci_lower": ":.2f",
            "ror_ci_upper": ":.2f",
            "fdr_q_value": ":.5f",
            "test_used": True,
            "haldane_correction_applied": True,
            "log2_ror": False,
            "neg_log10_fdr": False,
        },
        labels={
            "log2_ror": "log2(Reporting Odds Ratio)",
            "neg_log10_fdr": "-log10(Benjamini-Hochberg FDR q-value)",
            "drug_name": "GLP-1 Drug",
            "a": "Case Count (a)",
        },
        title="Volcano Plot: Disproportionality (log2 ROR) vs. Significance (-log10 FDR)",
    )
    fig.add_vline(x=0.0, line_dash="dash", line_color="gray", annotation_text="ROR = 1.0")
    fig.add_hline(
        y=-np.log10(max(alpha, 1e-10)),
        line_dash="dot",
        line_color="crimson",
        annotation_text=f"FDR = {alpha}",
    )
    fig.update_layout(height=480, legend_title_text="Drug / Signal Status")
    return fig


def build_forest_figure(df: pd.DataFrame, max_items: int = 15) -> go.Figure:
    """Create an interactive Plotly Forest Plot of ROR with 95% CI whiskers."""
    if df.empty:
        fig = go.Figure()
        fig.update_layout(title="No drug-event pairs available for Forest Plot.")
        return fig

    top_df = df.head(max_items).iloc[::-1].copy()
    top_df["label"] = top_df["drug_name"] + " | " + top_df["meddra_pt"]

    err_plus = (top_df["ror_ci_upper"] - top_df["ror"]).clip(lower=0.0)
    err_minus = (top_df["ror"] - top_df["ror_ci_lower"]).clip(lower=0.0)

    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=top_df["ror"],
            y=top_df["label"],
            mode="markers",
            marker=dict(
                size=10,
                color=np.where(top_df["is_signal"], "#d62728", "#1f77b4"),
            ),
            error_x=dict(
                type="data",
                symmetric=False,
                array=err_plus,
                arrayminus=err_minus,
                thickness=1.8,
            ),
            customdata=np.stack(
                [
                    top_df["a"],
                    top_df["ror_ci_lower"],
                    top_df["ror_ci_upper"],
                    top_df["fdr_q_value"],
                ],
                axis=-1,
            ),
            hovertemplate=(
                "<b>%{y}</b><br>"
                "Cases (a): %{customdata[0]}<br>"
                "ROR: %{x:.2f} (95% CI: %{customdata[1]:.2f} - %{customdata[2]:.2f})<br>"
                "FDR q-value: %{customdata[3]:.5f}<extra></extra>"
            ),
        )
    )
    fig.add_vline(x=1.0, line_dash="dash", line_color="gray", annotation_text="Null (ROR = 1)")
    fig.update_xaxes(type="log", title="Reporting Odds Ratio (log scale, 95% CI)")
    fig.update_yaxes(title="")
    fig.update_layout(
        title=f"Forest Plot: Top {len(top_df)} Drug-Event Pairs (ROR & 95% CI)",
        height=max(400, 32 * len(top_df) + 120),
        showlegend=False,
    )
    return fig


def build_safety_brief_markdown(
    filtered_df: pd.DataFrame,
    qc_summary: dict[str, Any] | None = None,
) -> str:
    """Generate a downloadable Markdown 'Safety Signal Brief' for clinical review."""
    generated_at = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    total_tested = len(filtered_df)
    sig_df = filtered_df[filtered_df["is_signal"]] if not filtered_df.empty else filtered_df
    sig_count = len(sig_df)

    lines: list[str] = [
        "# Pharmacovigilance Safety Signal Brief (openFDA FAERS — GLP-1 Class)",
        "",
        f"**Generated:** {generated_at}",
        "",
        f"> **Clinical Disclaimer:** {CLINICAL_DISCLAIMER}",
        "",
        "## Executive Summary",
        f"- **Drug-Event Pairs in Current View:** {total_tested}",
        f"- **Statistically Significant Signals (`ROR CI Lower > 1.0` & `FDR q < 0.05`):** {sig_count}",
    ]

    if qc_summary:
        dup = qc_summary.get("duplicates", {})
        dr = qc_summary.get("date_range", {})
        lines.extend(
            [
                f"- **FAERS Receive Date Span:** {dr.get('min_receivedate', 'N/A')} to {dr.get('max_receivedate', 'N/A')}",
                f"- **Unique `safetyreportid`s Audited:** {dup.get('unique_safetyreportids', 'N/A')} "
                f"({dup.get('duplicate_occurrences', 0)} duplicates removed & logged)",
            ]
        )

    lines.extend(["", "## Top Filtered Signals", ""])
    if filtered_df.empty:
        lines.append("_No drug-event pairs matched the selected filters._")
    else:
        lines.append(
            "| Drug | MedDRA Reaction | Cases (a) | ROR | 95% CI | FDR q-value | Test | Haldane +0.5 | Signal |"
        )
        lines.append("|---|---|---:|---:|---|---:|---|---|---|")
        for _, row in filtered_df.head(20).iterrows():
            ci_text = f"{row['ror_ci_lower']:.2f}–{row['ror_ci_upper']:.2f}"
            sig_label = "YES" if row["is_signal"] else "No"
            haldane_label = "Yes" if row["haldane_correction_applied"] else "No"
            lines.append(
                f"| {row['drug_name']} | {row['meddra_pt']} | {int(row['a'])} | "
                f"{row['ror']:.2f} | {ci_text} | {row['fdr_q_value']:.5f} | "
                f"{row['test_used']} | {haldane_label} | {sig_label} |"
            )

    lines.append("")
    return "\n".join(lines)


def render_tab_data_quality(qc_summary: dict[str, Any], qc_log_df: pd.DataFrame) -> None:
    """Render Tab 1: Data Quality & Reporting Trends."""
    st.subheader("Data Quality (QC) Overview & FAERS Reporting Trends")

    if qc_summary:
        dup = qc_summary.get("duplicates", {})
        miss = qc_summary.get("missingness", {})
        ser = miss.get("serious_overall", {})

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Raw Records Fetched", qc_summary.get("total_records", 0))
        c2.metric("Unique Reports", dup.get("unique_safetyreportids", 0))
        c3.metric("Duplicates Logged", dup.get("duplicate_occurrences", 0))
        c4.metric("Serious Reports (%)", f"{ser.get('serious_yes_pct', 0.0)}%")

        missing_df = pd.DataFrame(
            [
                {"Field": "Patient Weight", "Missing %": miss.get("patient_weight", {}).get("missing_pct", 0.0)},
                {"Field": "Patient Age", "Missing %": miss.get("patient_age", {}).get("missing_pct", 0.0)},
                {"Field": "Patient Sex (Null/Unknown)", "Missing %": miss.get("patient_sex", {}).get("effective_unspecified_pct", 0.0)},
                {"Field": "Overall Serious Flag", "Missing %": ser.get("missing_pct", 0.0)},
            ]
        )
        fig_miss = px.bar(
            missing_df,
            x="Field",
            y="Missing %",
            text="Missing %",
            title="FAERS Demographic & Seriousness Missingness Rates (%)",
            color="Missing %",
            color_continuous_scale="OrRd",
        )
        fig_miss.update_traces(texttemplate="%{text:.1f}%", textposition="outside")
        fig_miss.update_layout(yaxis_range=[0, 105], height=380, showlegend=False)
        st.plotly_chart(fig_miss, use_container_width=True)
    else:
        st.warning("QC summary file not found. Run `python -m src.qc_audit` first.")

    # Load Phase 2 SQL analytics directly from SQLite if available
    if DEFAULT_DB_PATH.exists():
        analytics = run_analytics_queries(DEFAULT_DB_PATH)
        if len(analytics) >= 3:
            _, q2_cols, q2_rows = analytics[1]
            q2_df = pd.DataFrame(q2_rows, columns=q2_cols)

            _, q3_cols, q3_rows = analytics[2]
            q3_df = pd.DataFrame(q3_rows, columns=q3_cols)

            col_left, col_right = st.columns(2)
            with col_left:
                melted = q2_df.melt(
                    id_vars=["drug_group", "total_reports"],
                    value_vars=["serious_rate_pct", "hospitalization_rate_pct", "death_rate_pct"],
                    var_name="Outcome",
                    value_name="Rate (%)",
                )
                fig_ser = px.bar(
                    melted,
                    x="drug_group",
                    y="Rate (%)",
                    color="Outcome",
                    barmode="group",
                    title="Serious Outcome Rates by Drug Group (%)",
                )
                fig_ser.update_layout(height=380)
                st.plotly_chart(fig_ser, use_container_width=True)

            with col_right:
                fig_q = px.bar(
                    q3_df,
                    x="receive_quarter",
                    y="report_count",
                    color="cohort_group",
                    barmode="group",
                    text="report_count",
                    title="Quarterly Unique Report Volume (GLP-1 vs. Background)",
                )
                fig_q.update_layout(height=380)
                st.plotly_chart(fig_q, use_container_width=True)
    else:
        st.info("Run `python -m src.load_db` to enable SQLite serious-outcome and quarterly trend charts.")

    with st.expander("View Full QC Audit Log (`qc_audit_log`)"):
        if not qc_log_df.empty:
            st.dataframe(qc_log_df, use_container_width=True)
        else:
            st.info("No SQLite `qc_audit_log` rows available yet.")


def render_tab_signal_explorer(
    signals_df: pd.DataFrame,
    qc_summary: dict[str, Any],
    selected_drugs: list[str],
    min_cases: int,
    max_fdr: float,
    only_significant: bool,
) -> None:
    """Render Tab 2: Interactive Safety Signal Explorer."""
    st.subheader("Interactive Safety Signal Explorer (ROR + 95% CI + BH-FDR)")

    if signals_df.empty:
        st.warning("Signal results not found. Run `python -m src.signal_detection` first.")
        return

    filtered = signals_df[
        (signals_df["drug_name"].isin(selected_drugs))
        & (signals_df["a"] >= min_cases)
        & (signals_df["fdr_q_value"] <= max_fdr)
    ].copy()
    if only_significant:
        filtered = filtered[filtered["is_signal"]]

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Pairs Shown", len(filtered))
    c2.metric("Significant Signals", int(filtered["is_signal"].sum()) if not filtered.empty else 0)
    c3.metric("Max ROR", f"{filtered['ror'].max():.2f}" if not filtered.empty else "N/A")
    c4.metric(
        "Haldane +0.5 Pairs",
        int(filtered["haldane_correction_applied"].sum()) if not filtered.empty else 0,
    )

    st.plotly_chart(build_volcano_figure(filtered, alpha=max_fdr), use_container_width=True)
    st.plotly_chart(build_forest_figure(filtered, max_items=15), use_container_width=True)

    st.markdown("### Downloadable Safety Signal Brief")
    brief_md = build_safety_brief_markdown(filtered, qc_summary)
    csv_bytes = filtered.to_csv(index=False).encode("utf-8")

    dl_col1, dl_col2 = st.columns(2)
    with dl_col1:
        st.download_button(
            label="Download Safety Signal Brief (.md)",
            data=brief_md.encode("utf-8"),
            file_name="glp1_safety_signal_brief.md",
            mime="text/markdown",
            use_container_width=True,
        )
    with dl_col2:
        st.download_button(
            label="Download Filtered Signals (.csv)",
            data=csv_bytes,
            file_name="glp1_filtered_signals.csv",
            mime="text/csv",
            use_container_width=True,
        )

    st.markdown("### Filtered Signal Table")
    st.dataframe(filtered, use_container_width=True)


def main() -> None:
    """Main entry point for the Streamlit dashboard."""
    st.set_page_config(
        page_title="Pharmacovigilance Signal Detector (FAERS)",
        layout="wide",
    )
    st.title("Pharmacovigilance & Adverse Event Signal Detector (openFDA FAERS)")
    st.warning(f"**Clinical Disclaimer:** {CLINICAL_DISCLAIMER}")

    signals_df = load_signals_dataframe()
    qc_summary = load_qc_summary()
    qc_log_df = load_qc_audit_log_from_db()

    st.sidebar.header("Signal Explorer Filters")
    available_drugs = (
        sorted(signals_df["drug_name"].unique().tolist())
        if not signals_df.empty
        else ["DULAGLUTIDE", "LIRAGLUTIDE", "SEMAGLUTIDE", "TIRZEPATIDE"]
    )
    selected_drugs = st.sidebar.multiselect(
        "Target GLP-1 Drugs",
        options=available_drugs,
        default=available_drugs,
    )
    min_cases = st.sidebar.slider("Minimum Case Count (a)", min_value=3, max_value=50, value=3)
    max_fdr = st.sidebar.slider(
        "Max FDR q-value Threshold", min_value=0.01, max_value=1.00, value=0.05, step=0.01
    )
    only_significant = st.sidebar.checkbox("Show Significant Signals Only", value=False)
    st.sidebar.info(CLINICAL_DISCLAIMER)

    tab1, tab2 = st.tabs(
        ["Tab 1: Data Quality & Reporting Trends", "Tab 2: Interactive Safety Signal Explorer"]
    )
    with tab1:
        render_tab_data_quality(qc_summary, qc_log_df)
    with tab2:
        render_tab_signal_explorer(
            signals_df=signals_df,
            qc_summary=qc_summary,
            selected_drugs=selected_drugs,
            min_cases=min_cases,
            max_fdr=max_fdr,
            only_significant=only_significant,
        )


if __name__ == "__main__":
    main()
