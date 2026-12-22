# Pharmacovigilance & Adverse Event Signal Detector (openFDA FAERS)

A modular, portfolio-grade pharmacovigilance pipeline analyzing real-world adverse event reports from the **openFDA Drug Adverse Event API (FAERS)** for **GLP-1 receptor agonists** (`semaglutide`, `liraglutide`, `tirzepatide`, `dulaglutide`) against a general FAERS background sample.

> **Clinical Disclaimer:** FAERS is a spontaneous reporting system subject to reporting bias, duplicate submissions, and missing clinical context. Signals detected via disproportionality analysis (e.g., Reporting Odds Ratios) indicate *statistical reporting disproportionality*, **not** proven causation or true clinical incidence rates.

---

## Project Structure

```text
pharma-signal-detector/
├── app/                   # (Phase 4) Interactive Streamlit + Plotly dashboard
├── data/
│   ├── raw/               # Locally cached openFDA JSON responses (git-ignored)
│   └── processed/         # Structured QC audit summaries & processed artifacts
├── sql/                   # (Phase 2) 3NF SQLite DDL & analytical SQL queries
├── src/
│   ├── fetch_faers.py     # Phase 1: openFDA ingestion with pagination & local caching
│   └── qc_audit.py        # Phase 1: Data Quality (QC) audit & plain-English report
├── tests/
│   └── test_phase1.py     # Unit tests for ingestion, caching, and QC audit logic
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

# 5. Run unit tests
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
