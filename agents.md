# Project Rules & Architecture Guidelines

## Role & Collaboration Style
- I am the project architect and analyst; you are my implementation partner.
- Build **one phase at a time**. Do not jump ahead to dashboards or modeling until I confirm the current phase works and its tests pass.
- Before writing complex logic (especially statistical formulas or SQL queries), explain the design choice in plain English with a brief rationale.
- Keep code modular, readable, and interview-ready (clean functions, type hints, docstrings, no monolithic scripts).

## Environment & Tech Stack
- OS: Windows 11 (use PowerShell-compatible commands and `pathlib` for cross-platform file paths).
- Python 3.12+ inside a local `venv`.
- Core stack: `requests`, `pandas`, `numpy`, `scipy`, `statsmodels`, `sqlite3`, `plotly`, `streamlit`, `unittest`.
- No paid APIs, no cloud databases, no heavy deep-learning dependencies.

## Data & Statistical Integrity Rules
- **Never silently drop bad data.** Always log missing values, duplicate `safetyreportid`s, and malformed records into a Data Quality (QC) audit summary.
- Cache raw API JSON responses locally under `data/raw/` so we do not hammer the openFDA API during development.
- Use **3NF relational design** in SQLite (`reports`, `drugs`, `reactions`, `qc_audit_log`).
- For signal detection, compute 2x2 contingency tables, **Reporting Odds Ratio (ROR)** with 95% confidence intervals, **Fisher's Exact / Chi-Square p-values**, and **Benjamini-Hochberg FDR correction** (`statsmodels.stats.multitest.multipletests`).
- Include clear clinical disclaimers: FAERS data shows *reporting disproportionality*, not proven causation.

## Testing & Documentation
- Write `unittest` unit tests for data cleaning, deduplication, and statistical calculations (including known edge cases like zero-cell counts).
- Keep `README.md` updated at the end of each phase with exact run instructions and key findings.