-- ============================================================================
-- Phase 2: 3NF Relational Schema for openFDA FAERS Pharmacovigilance Database
-- ============================================================================
-- Design rationale (Third Normal Form / 3NF):
--   1. `reports`   : One row per unique `safetyreportid` (patient case level).
--   2. `drugs`     : One-to-many child table of medications per report.
--   3. `reactions` : One-to-many child table of MedDRA adverse events per report.
--   4. `qc_audit_log`: Append-only audit trail recording duplicates, malformed
--                      records, and missingness counts (never silently dropped).
-- ============================================================================

PRAGMA foreign_keys = ON;

DROP TABLE IF EXISTS reactions;
DROP TABLE IF EXISTS drugs;
DROP TABLE IF EXISTS reports;
DROP TABLE IF EXISTS qc_audit_log;

CREATE TABLE reports (
    safetyreportid             TEXT PRIMARY KEY,
    safetyreportversion        INTEGER NOT NULL DEFAULT 1,
    receivedate                TEXT,
    receive_quarter            TEXT,
    cohort_source              TEXT NOT NULL,
    patient_age                REAL,
    patient_age_unit           TEXT,
    patient_sex                TEXT,
    patient_weight             REAL,
    serious                    INTEGER,
    serious_death              INTEGER,
    serious_hospitalization    INTEGER,
    serious_life_threatening   INTEGER,
    serious_disabling          INTEGER,
    serious_congenital_anomali INTEGER,
    serious_other              INTEGER
);

CREATE TABLE drugs (
    drug_id             INTEGER PRIMARY KEY AUTOINCREMENT,
    safetyreportid      TEXT NOT NULL,
    raw_drug_name       TEXT NOT NULL,
    generic_name        TEXT NOT NULL,
    drug_characterization TEXT,
    is_target_glp1      INTEGER NOT NULL DEFAULT 0 CHECK (is_target_glp1 IN (0, 1)),
    FOREIGN KEY (safetyreportid) REFERENCES reports (safetyreportid) ON DELETE CASCADE
);

CREATE TABLE reactions (
    reaction_id      INTEGER PRIMARY KEY AUTOINCREMENT,
    safetyreportid   TEXT NOT NULL,
    meddra_pt        TEXT NOT NULL,
    reaction_outcome TEXT,
    FOREIGN KEY (safetyreportid) REFERENCES reports (safetyreportid) ON DELETE CASCADE
);

CREATE TABLE qc_audit_log (
    audit_id          INTEGER PRIMARY KEY AUTOINCREMENT,
    run_timestamp_utc TEXT NOT NULL,
    stage             TEXT NOT NULL,
    issue_type        TEXT NOT NULL,
    affected_count    INTEGER NOT NULL,
    details           TEXT
);

-- Indexes to speed up analytical joins, drug filtering, and quarterly rollups
CREATE INDEX idx_reports_quarter ON reports (receive_quarter);
CREATE INDEX idx_drugs_report_id ON drugs (safetyreportid);
CREATE INDEX idx_drugs_generic_name ON drugs (generic_name);
CREATE INDEX idx_drugs_is_glp1 ON drugs (is_target_glp1);
CREATE INDEX idx_reactions_report_id ON reactions (safetyreportid);
CREATE INDEX idx_reactions_meddra_pt ON reactions (meddra_pt);
