-- Build the normalized MIMIC COPD database from the flat extract.
--   duckdb -bail /srv/project/db/mimic.duckdb -f /srv/project/db/build.sql
-- Re-runnable: drops and rebuilds every table. Needs exclusive access (nobody else connected).
-- -bail stops at the first error, so a failed type cast or primary key never leaves a half-built database looking fine.

SET memory_limit = '16GB';  -- shared box: leave RAM for everyone's R/Python

-- 1. Staging: the CSV exactly as-is, every column text. Types are applied once, below, so a bad value fails loudly.
CREATE SCHEMA IF NOT EXISTS raw;
CREATE OR REPLACE TABLE raw.smallcopd AS
SELECT * FROM read_csv('/srv/project/Data/SmallCopd.csv', header = true, all_varchar = true);

-- MIMIC ids written by pandas may carry a trailing ".0"; strip only that, anything else fails the cast.
CREATE OR REPLACE MACRO id(x) AS CAST(regexp_replace(x, '\.0$', '') AS BIGINT);
CREATE OR REPLACE MACRO ts(x) AS strptime(x, ['%m/%d/%Y %H:%M', '%m/%d/%Y %H:%M:%S', '%m/%d/%Y', '%Y-%m-%d %H:%M:%S', '%Y-%m-%d']);

-- 2. Dependency checks (aggregate counts only). A non-zero count means that column is NOT one value per key,
--    so it can't live in that table: the matching INSERT below will fail on its primary key.
WITH per AS (
  SELECT subject_id,
    count(DISTINCT coalesce(gender, '∅')) AS gender,
    count(DISTINCT coalesce(anchor_age, '∅')) AS anchor_age,
    count(DISTINCT coalesce(anchor_year, '∅')) AS anchor_year,
    count(DISTINCT coalesce(anchor_year_group, '∅')) AS anchor_year_group,
    count(DISTINCT coalesce(dod, '∅')) AS dod,
    count(DISTINCT coalesce(age_group, '∅')) AS age_group,
    count(DISTINCT coalesce(copd, '∅')) AS copd,
    count(DISTINCT coalesce(deceased, '∅')) AS deceased,
    count(DISTINCT coalesce(insurance, '∅')) AS insurance,
    count(DISTINCT coalesce(race, '∅')) AS race,
    count(DISTINCT coalesce(language, '∅')) AS language,
    count(DISTINCT coalesce(marital_status, '∅')) AS marital_status
  FROM raw.smallcopd GROUP BY subject_id)
SELECT 'patients' AS target_table, col, count(*) FILTER (WHERE n > 1) AS keys_with_multiple_values
FROM (UNPIVOT per ON COLUMNS(* EXCLUDE (subject_id)) INTO NAME col VALUE n)
GROUP BY col
UNION ALL
SELECT 'lab_items', col, count(*) FILTER (WHERE n > 1)
FROM (UNPIVOT (
  SELECT itemid,
    count(DISTINCT coalesce(label, '∅')) AS label,
    count(DISTINCT coalesce(fluid, '∅')) AS fluid,
    count(DISTINCT coalesce(category, '∅')) AS category
  FROM raw.smallcopd GROUP BY itemid) ON COLUMNS(* EXCLUDE (itemid)) INTO NAME col VALUE n)
GROUP BY col
ORDER BY target_table, col;

-- 3. Normalized tables.
DROP TABLE IF EXISTS lab_events;
DROP TABLE IF EXISTS lab_items;
DROP TABLE IF EXISTS patients;

-- One row per patient. insurance/race/language/marital_status are admission-level in MIMIC-IV; if the checks show
-- they vary within a patient, move them to lab_events (or an admissions table keyed by hadm_id).
CREATE TABLE patients (
  subject_id        BIGINT PRIMARY KEY,
  gender            VARCHAR,
  anchor_age        INTEGER,
  anchor_year       INTEGER,
  anchor_year_group VARCHAR,
  dod               DATE,
  age_group         VARCHAR,
  copd              VARCHAR,
  deceased          VARCHAR,
  insurance         VARCHAR,
  race              VARCHAR,
  language          VARCHAR,
  marital_status    VARCHAR
);
INSERT INTO patients
SELECT DISTINCT id(subject_id), gender, CAST(anchor_age AS INTEGER), CAST(anchor_year AS INTEGER), anchor_year_group,
  CAST(ts(dod) AS DATE), age_group, copd, deceased, insurance, race, language, marital_status
FROM raw.smallcopd;

-- MIMIC-IV d_labitems: one row per lab item.
CREATE TABLE lab_items (
  itemid   INTEGER PRIMARY KEY,
  label    VARCHAR,
  fluid    VARCHAR,
  category VARCHAR
);
INSERT INTO lab_items
SELECT DISTINCT CAST(id(itemid) AS INTEGER), label, fluid, category FROM raw.smallcopd;

-- MIMIC-IV labevents: one row per lab result. The two leading pandas index columns are dropped.
CREATE TABLE lab_events (
  labevent_id       BIGINT PRIMARY KEY,
  subject_id        BIGINT NOT NULL REFERENCES patients (subject_id),
  hadm_id           BIGINT,
  specimen_id       BIGINT,
  itemid            INTEGER NOT NULL REFERENCES lab_items (itemid),
  order_provider_id VARCHAR,
  charttime         TIMESTAMP,
  storetime         TIMESTAMP,
  value             VARCHAR,
  valuenum          DOUBLE,
  valueuom          VARCHAR,
  ref_range_lower   DOUBLE,
  ref_range_upper   DOUBLE,
  flag              VARCHAR,
  priority          VARCHAR,
  comments          VARCHAR,
  lab_events_hosp   VARCHAR
);
INSERT INTO lab_events
SELECT id(labevent_id), id(subject_id), id(hadm_id), id(specimen_id), CAST(id(itemid) AS INTEGER), order_provider_id,
  ts(charttime), ts(storetime), value, CAST(valuenum AS DOUBLE), valueuom,
  CAST(ref_range_lower AS DOUBLE), CAST(ref_range_upper AS DOUBLE), flag, priority, comments, lab_events_hosp
FROM raw.smallcopd;

-- 4. Row counts: every staged row must land in lab_events.
SELECT (SELECT count(*) FROM raw.smallcopd) AS staged_rows, (SELECT count(*) FROM lab_events) AS lab_events,
       (SELECT count(*) FROM patients) AS patients, (SELECT count(*) FROM lab_items) AS lab_items;
