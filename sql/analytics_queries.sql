-- ============================================================================
-- Phase 2: Analytical SQL Queries (CTEs + Window Functions)
-- Database: data/faers.db (3NF SQLite Schema)
-- ============================================================================

-- Query 1: Top 5 Adverse Events (MedDRA Preferred Terms) per Target GLP-1 Drug
-- Uses a CTE to count unique patient reports per (generic_name, meddra_pt) pair
-- and window functions to rank events and compute each event's share per drug.
WITH glp1_drug_reactions AS (
    SELECT
        d.generic_name,
        rx.meddra_pt,
        COUNT(DISTINCT d.safetyreportid) AS report_count
    FROM drugs AS d
    INNER JOIN reactions AS rx
        ON d.safetyreportid = rx.safetyreportid
    WHERE d.is_target_glp1 = 1
    GROUP BY d.generic_name, rx.meddra_pt
),
ranked_reactions AS (
    SELECT
        generic_name,
        meddra_pt,
        report_count,
        DENSE_RANK() OVER (
            PARTITION BY generic_name
            ORDER BY report_count DESC, meddra_pt ASC
        ) AS event_rank,
        ROUND(
            100.0 * report_count
            / SUM(report_count) OVER (PARTITION BY generic_name),
            2
        ) AS share_of_drug_mentions_pct
    FROM glp1_drug_reactions
)
SELECT
    generic_name,
    event_rank,
    meddra_pt,
    report_count,
    share_of_drug_mentions_pct
FROM ranked_reactions
WHERE event_rank <= 5
ORDER BY generic_name ASC, event_rank ASC;


-- Query 2: Serious Outcome Rates by Target GLP-1 Drug vs. Background Non-GLP-1
-- Uses a CTE to map each unique report to its drug group, computes serious,
-- hospitalization, and death rates, and ranks groups by seriousness rate.
WITH report_groups AS (
    SELECT DISTINCT
        r.safetyreportid,
        d.generic_name AS drug_group,
        r.serious,
        r.serious_hospitalization,
        r.serious_death,
        r.serious_life_threatening
    FROM reports AS r
    INNER JOIN drugs AS d
        ON r.safetyreportid = d.safetyreportid
    WHERE d.is_target_glp1 = 1

    UNION ALL

    SELECT
        r.safetyreportid,
        'BACKGROUND_NON_GLP1' AS drug_group,
        r.serious,
        r.serious_hospitalization,
        r.serious_death,
        r.serious_life_threatening
    FROM reports AS r
    WHERE NOT EXISTS (
        SELECT 1
        FROM drugs AS d
        WHERE d.safetyreportid = r.safetyreportid
          AND d.is_target_glp1 = 1
    )
),
group_metrics AS (
    SELECT
        drug_group,
        COUNT(DISTINCT safetyreportid) AS total_reports,
        ROUND(100.0 * AVG(COALESCE(serious, 0)), 2) AS serious_rate_pct,
        ROUND(100.0 * AVG(COALESCE(serious_hospitalization, 0)), 2) AS hospitalization_rate_pct,
        ROUND(100.0 * AVG(COALESCE(serious_death, 0)), 2) AS death_rate_pct
    FROM report_groups
    GROUP BY drug_group
)
SELECT
    RANK() OVER (ORDER BY serious_rate_pct DESC) AS seriousness_rank,
    drug_group,
    total_reports,
    serious_rate_pct,
    hospitalization_rate_pct,
    death_rate_pct
FROM group_metrics
ORDER BY seriousness_rank ASC, total_reports DESC;


-- Query 3: Quarterly Reporting Trends (GLP-1 vs. Background Non-GLP-1)
-- Uses a CTE to tag each unique report as GLP-1 or Background and window
-- functions to compute cumulative report totals and quarter-over-quarter delta.
WITH tagged_reports AS (
    SELECT
        r.safetyreportid,
        COALESCE(r.receive_quarter, 'UNKNOWN') AS receive_quarter,
        CASE
            WHEN EXISTS (
                SELECT 1
                FROM drugs AS d
                WHERE d.safetyreportid = r.safetyreportid
                  AND d.is_target_glp1 = 1
            ) THEN 'GLP-1'
            ELSE 'Background'
        END AS cohort_group,
        COALESCE(r.serious, 0) AS is_serious
    FROM reports AS r
),
quarterly_counts AS (
    SELECT
        receive_quarter,
        cohort_group,
        COUNT(DISTINCT safetyreportid) AS report_count,
        ROUND(100.0 * AVG(is_serious), 2) AS serious_rate_pct
    FROM tagged_reports
    GROUP BY receive_quarter, cohort_group
)
SELECT
    receive_quarter,
    cohort_group,
    report_count,
    serious_rate_pct,
    SUM(report_count) OVER (
        PARTITION BY cohort_group
        ORDER BY receive_quarter ASC
    ) AS cumulative_reports,
    report_count - LAG(report_count) OVER (
        PARTITION BY cohort_group
        ORDER BY receive_quarter ASC
    ) AS qoq_change
FROM quarterly_counts
ORDER BY receive_quarter ASC, cohort_group ASC;
