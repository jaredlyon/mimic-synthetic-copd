"""Write a FAKE SmallCopd-shaped CSV (made-up values, same 34-column header) for testing build.sql.
usage: python3 fake_csv.py out.csv [--break]   (--break gives one patient two insurance values)"""
import csv, sys

hdr = ["", "Unnamed: 0", "labevent_id", "subject_id", "hadm_id", "specimen_id", "itemid", "order_provider_id",
       "charttime", "storetime", "value", "valuenum", "valueuom", "ref_range_lower", "ref_range_upper", "flag",
       "priority", "comments", "lab_events_hosp", "label", "fluid", "category", "gender", "anchor_age",
       "anchor_year", "anchor_year_group", "dod", "age_group", "copd", "deceased", "insurance", "race", "language",
       "marital_status"]
items = {1: ("Item A", "Blood", "Chemistry"), 2: ("Item B", "Blood", "Hematology"), 3: ("Item C", "Urine", "Chemistry")}
rows = []
for s in range(5):
    sid = 1000 + s
    for e in range(6):
        it = e % 3 + 1
        ins = "Medicare" if not ("--break" in sys.argv and s == 2 and e == 5) else "Medicaid"
        rows.append([len(rows), len(rows), 5000 + len(rows), sid, "" if e % 2 else f"{2000 + s}.0", 7000 + e, it, "",
                     f"01/0{e + 1}/2150 10:3{e}", f"01/0{e + 1}/2150 11:3{e}", "x" if e == 4 else f"{e}.5",
                     "" if e == 4 else f"{e}.5", "mg/dL", "1", "9", "abnormal" if e == 3 else "", "ROUTINE",
                     "___" if e == 4 else "", "1", *items[it], "F" if s % 2 else "M", 60 + s, 2150,
                     "2011 - 2013", "02/03/2152" if s == 0 else "", "60-69", s % 2, 1 if s == 0 else 0, ins,
                     "WHITE", "English", "MARRIED"])
with open(sys.argv[1], "w", newline="") as f:
    csv.writer(f).writerows([hdr] + rows)
