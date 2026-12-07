-- Arm C diagnostic: serial correlation within a patient's series of the same lab type.
-- The de-identified release has no timestamps, so this runs on the database (lab_events.charttime).
--   mkdir -p /srv/project/runs/arm_C0/serial_diagnostic
--   duckdb -readonly /srv/project/db/mimic.duckdb -f arm_C_serial_diagnostic.sql
-- Writes aggregates only, per lab type with >= 11 patients (small-cell rule), plus a pooled row.
--
-- Model checked: value = patient level + AR(1) noise, the structure Arm C generates.
-- Successive differences cancel the patient level exactly, and for AR(1) noise with coefficient phi
-- corr(d_t, d_{t-1}) = -(1 - phi) / 2, so phi = 1 + 2 * corr. This avoids the downward bias of
-- correlating mean-centred values. phi near 0: the random intercept is enough; clearly above 0:
-- consecutive labs stay correlated beyond it. Labs are not evenly spaced; see median_gap_hours.
-- var_diff = Var(d_t) = 2 * s2 * (1 - phi), where s2 is the AR(1) noise variance; the Arm C generator uses it
-- to split each lab type's total variance into a patient level and AR(1) noise.

CREATE TEMP TABLE diffs AS
WITH d AS (
  SELECT itemid, subject_id, labevent_id, charttime,
         valuenum - lag(valuenum) OVER s AS dv,
         date_diff('minute', lag(charttime) OVER s, charttime) / 60.0 AS gap_hours
  FROM lab_events
  WHERE valuenum IS NOT NULL AND charttime IS NOT NULL
  WINDOW s AS (PARTITION BY subject_id, itemid ORDER BY charttime, labevent_id)
)
SELECT itemid, subject_id, gap_hours, dv,
       lag(dv) OVER (PARTITION BY subject_id, itemid ORDER BY charttime, labevent_id) AS dv_prev
FROM d
WHERE dv IS NOT NULL;

CREATE TEMP TABLE kept AS
SELECT itemid FROM diffs WHERE dv_prev IS NOT NULL GROUP BY itemid HAVING count(DISTINCT subject_id) >= 11;

COPY (
  SELECT itemid,
         count(DISTINCT subject_id) AS n_patients,
         count(*) AS n_pairs,
         1 + 2 * corr(dv, dv_prev) AS phi_ar1,
         var_samp(dv) AS var_diff,
         median(gap_hours) AS median_gap_hours
  FROM diffs
  WHERE dv_prev IS NOT NULL AND itemid IN (SELECT itemid FROM kept)
  GROUP BY itemid
  ORDER BY itemid
) TO '/srv/project/runs/arm_C0/serial_diagnostic/serial_by_item.csv' (HEADER);

COPY (
  SELECT count(DISTINCT itemid) AS n_lab_types,
         count(*) AS n_pairs,
         1 + 2 * corr(dv, dv_prev) AS pooled_phi_ar1,
         median(gap_hours) AS median_gap_hours
  FROM diffs
  WHERE dv_prev IS NOT NULL AND itemid IN (SELECT itemid FROM kept)
) TO '/srv/project/runs/arm_C0/serial_diagnostic/serial_pooled.csv' (HEADER);
