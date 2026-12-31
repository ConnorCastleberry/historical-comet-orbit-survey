"""Build the release copy of the record catalogue (Zenodo v1.0) from data/comet_records_master.csv/.xlsx.

The master files are left unchanged, because every analysis script reads them.  The release copy
  * adds the grades of the orbit-test rule (code/grades.py: rule_grades) for each record and event;
  * keeps the earlier expert-review verdicts, renamed "Expert-review note (not a grade)";
  * marks the two non-comet records (SN 1604, SN 1181 duplicate) as REJECTED;
  * applies the text corrections listed in ERRATA (data/release/ERRATA.md).
Run from the repository root:  python3 code/build_release.py
"""
import csv, os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grades as G
import openpyxl
from openpyxl.styles import Font

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "release")
os.makedirs(OUT, exist_ok=True)
REC, EV = G.rule_grades()
NONCOMET = {"M01166": "REJECTED (not a separate object: duplicate of the SN 1181 record, misfiled under Shaoxing 8)"}
GRADE_COL, EVGRADE_COL = "Grade (orbit-test rule)", "Event grade (orbit-test rule)"
RENAME = {"Strict classification": "Expert-review note (not a grade)", "Strict basis": "Expert-review basis"}

# Text corrections: (Master ID, column, old substring or None for whole value, new value)
ERRATA = [
    ("M01101", "Notes", "502 AH (=1108/9)", "501 AH (=1107/8)"),
    ("M01103", "Observing location", None, "Maghrib (Ifriqiya)"),
    ("M01302", "Notes", None, "Release correction: the record is the Great Comet of 1264 (C/1264 N1), filed one lunar year late (662 AH read as 663). Original note: "),
    ("M01303", "Notes", None, "Release correction: parallel of M01302; the Great Comet of 1264 (C/1264 N1), filed one lunar year late. Original note: "),
    ("M01166", "Notes", None, "Release correction: this 185-day guest star is the record of SN 1181 filed under the wrong reign (Shaoxing 8 for Chunxi 8); it is not a new object. Original note: "),
]
PREFIX = {"M01302", "M01303", "M01166"}   # these prepend the correction to the original note

def grade_of(r):
    mid = r["Master ID"]
    if mid in NONCOMET:
        return NONCOMET[mid]
    if r["Strict classification"].startswith("NOT A COMET"):
        return "REJECTED (not a comet: SN 1604)"
    return REC.get(mid, "NOT TESTED")

def ev_grade(e):
    if not e:
        return ""
    return EV.get(e, "NOT TESTED")

def apply_errata(r):
    for mid, col, old, new in ERRATA:
        if r["Master ID"] != mid:
            continue
        if mid in PREFIX:
            r[col] = new + r[col]
        elif old is None:
            r[col] = new
        else:
            assert old in r[col], (mid, old)
            r[col] = r[col].replace(old, new)
    return r

src = os.path.join(ROOT, "data", "comet_records_master.csv")
with open(src, encoding="utf-8-sig") as f:
    rd = csv.DictReader(f); hdr = rd.fieldnames; rows = [apply_errata(r) for r in rd]
i = hdr.index("Strict classification")
new_hdr = hdr[:i] + [GRADE_COL, EVGRADE_COL] + [RENAME.get(h, h) for h in hdr[i:]]
out_rows = []
for r in rows:
    vals = [r[h] for h in hdr]
    out_rows.append(vals[:i] + [grade_of(r), ev_grade(r["Event ID"])] + vals[i:])
with open(os.path.join(OUT, "comet_records_release.csv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f); w.writerow(new_hdr); w.writerows(out_rows)

wb = openpyxl.load_workbook(os.path.join(ROOT, "data", "comet_records_master.xlsx"))
def replace_sheet(name, header, data):
    idx = wb.sheetnames.index(name); del wb[name]
    ws = wb.create_sheet(name, idx); ws.append(header); [ws.append(d) for d in data]
    for c in ws[1]: c.font = Font(bold=True)
    ws.freeze_panes = "B2"; ws.auto_filter.ref = ws.dimensions
    return ws
replace_sheet("All records", new_hdr, out_rows)

ws = wb["Events"]; ev_rows = list(ws.iter_rows(values_only=True)); eh = list(ev_rows[0])
j = eh.index("Strict classification")
eh2 = eh[:j] + [GRADE_COL] + [RENAME.get(h, h) for h in eh[j:]]
nc_events = {r["Event ID"] for r in rows if r["Strict classification"].startswith("NOT A COMET")} - \
            {r["Event ID"] for r in rows if not r["Strict classification"].startswith("NOT A COMET")}
ed = []
for v in ev_rows[1:]:
    e = v[0]; g = "REJECTED (not a comet: SN 1604)" if e in nc_events else ev_grade(e)
    ed.append(list(v[:j]) + [g] + list(v[j:]))
replace_sheet("Events", eh2, ed)

for name in ("Candidates",):
    ws = wb[name]
    for c in ws[1]:
        if c.value in RENAME: c.value = RENAME[c.value]

# Findings: add the rule grades of the events holding each finding's records, and correct F20.
ws = wb["Findings"]; fr = list(ws.iter_rows(values_only=True)); fh = list(fr[0])
src_to_ev = {r["Source file + original id"].split(" : ")[-1].strip(): r["Event ID"] for r in rows}
def ids_in(s):
    out = []
    for tok in re.split(r"[;|,]\s*", str(s or "")):
        tok = tok.strip().split(" ")[0]
        m = re.match(r"^(.*-)(\d+)\.\.(\d+)$", tok)
        if m:
            w_ = len(m.group(2)); out += [f"{m.group(1)}{k:0{w_}d}" for k in range(int(m.group(2)), int(m.group(3)) + 1)]
        elif tok:
            out.append(tok)
    return out
fd = []
for v in fr[1:]:
    v = list(v)
    evs = sorted({src_to_ev[i] for i in ids_in(v[2]) if src_to_ev.get(i)})
    g = "; ".join(f"{e} {ev_grade(e)}" for e in evs) or "-"
    if v[0] == "F20":
        v[4] = "reclassified: duplicate of the SN 1181 record (misfiled under Shaoxing 8); not a new object"
        g = "REJECTED (SN 1181 duplicate)"
    if v[0] == "F22":
        g = "REJECTED (not a comet: SN 1604)"
    fd.append(v[:5] + [g] + v[5:])
replace_sheet("Findings", fh[:5] + ["Rule grade of the events holding these records (release v1.0)"] + fh[5:], fd)

ws = wb["README"]
notes = ["RELEASE v1.0 (Zenodo doi:10.5281/zenodo.25843919): built by code/build_release.py from the master workbook.",
         "  The grade of each record and event is the column 'Grade (orbit-test rule)' / 'Event grade (orbit-test rule)' (code/grades.py: rule_grades).",
         "  'Expert-review note (not a grade)' is the verdict of the earlier expert reviews, kept for reference; it is not the grade.",
         "  The Findings sheet gives the verdicts of the project's lead reviews; where these differ from the rule grade, the rule grade applies.",
         "  Text corrections applied in this release are listed in ERRATA.md. Licence: CC BY 4.0 (data); MIT (code).", ""]
ws.insert_rows(1, len(notes))
for k, t in enumerate(notes, 1):
    ws.cell(row=k, column=1, value=t)
wb.save(os.path.join(OUT, "comet_records_release.xlsx"))
from collections import Counter
print("records:", Counter(r[i] for r in out_rows).most_common())
print("events:", Counter(d[j] for d in ed).most_common())
