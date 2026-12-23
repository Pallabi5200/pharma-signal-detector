# Pharmacovigilance & Adverse Event Signal Detector (openFDA FAERS)

A modular, portfolio-grade pharmacovigilance pipeline analyzing real-world adverse event reports from the **openFDA Drug Adverse Event API (FAERS)** for **GLP-1 receptor agonists** (`semaglutide`, `liraglutide`, `tirzepatide`, `dulaglutide`) against a general FAERS background sample.

> **Clinical Disclaimer:** FAERS is a spontaneous reporting system subject to reporting bias, duplicate submissions, and missing clinical context. Signals detected via disproportionality analysis (e.g., Reporting Odds Ratios) indicate *statistical reporting disproportionality*, **not** proven causation or true clinical incidence rates.

---

## Project Structure

```text
pharma-signal-detector/
├── .github/workflows/
│   └── ci.yml             # Phase 4: GitHub Actions CI running unittest on push/PR
├── app/
│   └── dashboard.py       # Phase 4: Two-tab Streamlit + Plotly Safety Signal Dashboard
├── data/
│   ├── raw/               # Locally cached openFDA JSON responses (git-ignored)
│   └── processed/         # Structured QC audit summaries & signal detection CSV
├── sql/
│   ├── schema.sql         # Phase 2: 3NF SQLite DDL (reports, drugs, reactions, qc_audit_log)
│   └── analytics_queries.sql # Phase 2: CTE + window function queries
├── src/
│   ├── fetch_faers.py     # Phase 1: openFDA ingestion with pagination & local caching
│   ├── qc_audit.py        # Phase 1: Data Quality (QC) audit & plain-English report
│   ├── load_db.py         # Phase 2: ETL normalization, deduplication & SQLite loader
│   └── signal_detection.py # Phase 3: 2x2 ROR, 95% CI, Fisher/Chi-Square & BH-FDR engine
├── tests/
│   ├── test_phase1.py     # Unit tests for ingestion, caching, and QC audit logic
│   ├── test_phase2.py     # Unit tests for 3NF schema, deduplication, and SQL queries
│   ├── test_signal_detection.py # Unit tests for ROR, Haldane-Anscombe, and FDR math
│   └── test_phase4.py     # Unit tests for Volcano/Forest plots and Markdown brief
├── .gitignore
├── requirements.txt
└── README.md
```

---

## Setup & Run Instructions (Windows PowerShell)

```powershell
# 1. Create and activate local virtual environment
python -m venv venv
.\venv\Scripts\Activate.ps1

# 2. Install dependencies
pip install -r requirements.txt

# 3. Phase 1: Fetch & locally cache openFDA FAERS data (500 GLP-1 + 500 background)
python -m src.fetch_faers

# 4. Phase 1: Run Data Quality (QC) audit on cached JSON
python -m src.qc_audit

# 5. Phase 2: Build 3NF SQLite database (data/faers.db) & preview analytical SQL queries
python -m src.load_db --run-analytics

# 6. Phase 3: Run biostatistics signal detection (ROR + 95% CI + BH-FDR)
python -m src.signal_detection

# 7. Phase 4: Launch the interactive Streamlit + Plotly dashboard
streamlit run app/dashboard.py

# 8. Run all unit tests (Phases 1–4)
python -m unittest discover -s tests -v
```

> Use `python -m src.fetch_faers --force` only when you intentionally want to bypass the local cache under `data/raw/` and re-query openFDA.

---

## Phase 1 Findings (Setup, Ingestion & QC Audit)

Initial sample fetched from `https://api.fda.gov/drug/event.json` (`receivedate` span `20260928` – `20260930`):

- **Sample Size:** 1,000 raw records (500 `glp1` cohort + 500 `background` cohort) -> **976 unique `safetyreportid`s**.
- **Duplicates:** **24 duplicate `safetyreportid` occurrences**, all arising from cross-cohort overlap (GLP-1 reports naturally appearing in the general FAERS background sample). Zero within-cohort duplicates and zero malformed records.
- **Demographic Missingness:**
  - Patient Weight missing: **86.9%**
  - Patient Age missing: **47.2%**
  - Patient Sex missing/unspecified: **17.0%**
- **Seriousness Flags:** `serious` and all 6 specific outcome flags (`seriousnessdeath`, `seriousnesshospitalization`, etc.) are **0% missing** (coded `"1"` = Yes, `"2"` = No). Overall, **44.9%** of reports are flagged serious, with **14.6%** hospitalization and **4.0%** death.
- **Drug Name Fragmentation (Raw `medicinalproduct`):** Brand and device variants dominate (`ZEPBOUND KWIKPEN`, `ZEPBOUND`, `MOUNJARO`, `TIRZEPATIDE`, `OZEMPIC`, `TRULICITY`), confirming the need for standardized generic-name mapping in Phase 2.
- **Top MedDRA Reactions (`reactionmeddrapt`):** `Incorrect dose administered` (64), `Nausea` (62), `Drug ineffective` (61), `Off label use` (48), `Fatigue` (34), `Diarrhoea` (30), `Vomiting` (30), `Impaired gastric emptying` (22).

---

## Phase 2 Findings (3NF SQLite Database & Analytical SQL)

Normalized raw JSON into `data/faers.db` (`reports`, `drugs`, `reactions`, `qc_audit_log`):

- **Table Counts:** `976` unique `reports` (24 cross-cohort duplicates removed and logged), `3,036` normalized `drugs` rows, `2,248` `reactions` rows, and `9` `qc_audit_log` entries.
- **Top Adverse Events per GLP-1 Drug (CTE + `DENSE_RANK`):** `Impaired gastric emptying` ranked #1 for both `SEMAGLUTIDE` (10.57%) and `DULAGLUTIDE` (11.29%), while `LIRAGLUTIDE` showed device-related reports (`Device malfunction`, `Device mechanical issue`).
- **Serious Outcome Rates (CTE + `RANK`):** Across unique reports in this snapshot, serious rates were `89.47%` for `SEMAGLUTIDE` (n=38), `82.61%` for `DULAGLUTIDE` (n=23), `58.57%` for `BACKGROUND_NON_GLP1` (n=449), `47.06%` for `LIRAGLUTIDE` (n=17), and `29.31%` for `TIRZEPATIDE` (n=464, driven heavily by non-serious pen/dosing reports).
- **Quarterly Reporting Trends (CTE + `SUM`/`LAG` Window Functions):** In `2026-Q3`, `527` unique reports involved a target GLP-1 drug vs. `449` non-GLP-1 background reports.

---

## Phase 3 Findings (Biostatistics Signal Detection Engine)

Computed case-level 2x2 contingency tables, Reporting Odds Ratios (ROR) with 95% Woolf CIs (with Haldane-Anscombe `+0.5` correction on zero cells), Fisher's Exact / Yates-corrected Chi-Square p-values, and Benjamini-Hochberg FDR q-values (`data/processed/signal_detection_results.csv`):

- **Summary:** `82` `(drug, MedDRA reaction)` pairs met `a >= 3` -> **`17` statistically significant signals** (`ROR CI lower > 1.0` and `FDR q < 0.05`).
- **Edge-Case & Test Transparency:** Haldane-Anscombe `+0.5` correction applied to `14` zero-cell pairs; Cochran's rule selected `Fisher's Exact` for `53` pairs and `Chi-Square` for `29` pairs.
- **Notable Clinical Signals:**
  - `SEMAGLUTIDE` + `Impaired gastric emptying`: `a=13`, `ROR=60.45` (95% CI `23.00–158.85`), `FDR q < 0.00001`
  - `DULAGLUTIDE` + `Impaired gastric emptying`: `a=7`, `ROR=29.34` (95% CI `10.44–82.45`), `FDR q < 0.00001`
  - `TIRZEPATIDE` + `Nausea`: `a=53`, `ROR=8.12` (95% CI `3.82–17.28`), `FDR q < 0.00001`
  - `TIRZEPATIDE` + `Vomiting`: `a=25`, `ROR=5.77` (95% CI `2.19–15.21`), `FDR q = 0.00093`
  - `TIRZEPATIDE` + `Constipation`: `a=16`, `ROR=9.11` (95% CI `2.08–39.83`), `FDR q = 0.00515`
  - `DULAGLUTIDE` + `Intestinal obstruction`: `a=3`, `ROR=35.59` (95% CI `7.47–169.54`), `FDR q = 0.00221`

---

## Phase 4 (Interactive Dashboard & GitHub Actions CI)

- **Two-Tab Streamlit + Plotly Dashboard (`app/dashboard.py`):**
  - **Tab 1 — Data Quality & Reporting Trends:** KPI cards, missingness bar chart, serious outcome rates by drug group, quarterly report volume, and expandable `qc_audit_log`.
  - **Tab 2 — Interactive Safety Signal Explorer:** Sidebar filters (GLP-1 drug, minimum case count `a`, max FDR threshold, significant-only toggle), interactive **Volcano Plot** (`log2(ROR)` vs. `-log10(FDR q-value)`), **Forest Plot** (ROR + 95% CI whiskers on a log scale), filterable results table, and one-click downloadable **Safety Signal Brief** (`.md` and `.csv`).
- **Continuous Integration (`.github/workflows/ci.yml`):** Automatically runs `python -m unittest discover -s tests -v` on every push and pull request to `main`.
