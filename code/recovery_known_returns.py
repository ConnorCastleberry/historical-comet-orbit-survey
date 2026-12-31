"""Recovery of the established returns of periodic comets, and known returns versus new candidates.

Run from the repository root (after make_figures.py):  python3 code/recovery_known_returns.py

Established returns are the catalogue records whose "Previously linked comet" column carries an
"established" literature link to 1P, 109P, 55P or 12P; one row per return, with the best rule and
reviewed grade over the events holding its records.  The second table splits the STRONG and
PLAUSIBLE events (rule and reviewed grades) into established or proposed returns of periodic
comets and other events.  It also lists the apparitions split into two events by a misdated
record (the duplicates are flagged, not merged).
Outputs: data/derived/table_recovery_known_returns.csv, data/derived/table_known_vs_new.csv
"""
import os
import re
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "data", "derived")
O = {"STRONG": 0, "PLAUSIBLE": 1, "WEAK": 2, "REJECTED": 3, "NO FIT": 4, "NOT TESTED": 5}
# misdated duplicate events (event -> event of the same apparition)
DUPLICATES = {"E0238": "E0237", "E0305": "E0303", "E0412": "E0414", "E0286": "E0285", "E0558": "E0553"}


def main():
    d = pd.read_csv(os.path.join(ROOT, "data", "comet_records_master.csv"))
    g = pd.read_csv(os.path.join(T, "event_grades.csv")).set_index("Event ID")
    L = d["Previously linked comet"].fillna("")
    k = d[L.str.contains("established") & L.str.contains(r"literature: (?:1P|109P|55P|12P)", regex=True)]
    ev = k.groupby("Event ID")["Previously linked comet"].first().str.extract(r"literature: ([^;]*);")[0].to_frame("return").join(g)
    rows = []
    for ret, x in ev.groupby("return"):
        rows.append(dict(return_=ret, events=" ".join(x.index), first_year=round(x["First year (number)"].min(), 1),
                         rule_grade=min(x.rule_grade, key=O.get), reviewed_grade=min(x.reviewed_grade, key=O.get)))
    r = pd.DataFrame(rows).rename(columns={"return_": "return"}).sort_values("first_year")
    r.to_csv(os.path.join(T, "table_recovery_known_returns.csv"), index=False)
    print(r.to_string(index=False))
    tested = r[r.rule_grade != "NOT TESTED"]
    print("established returns", len(r), "tested", len(tested))
    print("rule:", tested.rule_grade.value_counts().to_dict(), "| reviewed:", tested.reviewed_grade.value_counts().to_dict())
    # periodic returns among STRONG/PLAUSIBLE events, classified by the fit that gives the grade (revision 12;
    # earlier revisions used the catalogue link, which counted 65 (graded through C/1924 R1 and others) as a
    # periodic return and 1385 (graded through 12P itself) as not).  The reviewed grades keep the catalogue link.
    per = d["Previously linked comet"].fillna("").str.contains(r"^(?:probably )?(?:1P|109P|55P|12P|153P)|literature: (?:1P|109P|55P|12P|153P)", regex=True)
    pev_link = set(d.loc[per, "Event ID"])
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import grades
    gf = grades.graded_fits(ROOT)
    pev_fit = {e for e, cs in gf.items() if any(re.match(r"^(?:1P|12P|55P|109P|153P)/", c) for c in cs)}
    out = []
    for col in ("rule_grade", "reviewed_grade"):
        for gr in ("STRONG", "PLAUSIBLE"):
            e = g.index[g[col] == gr]
            pev = pev_fit if col == "rule_grade" else pev_link
            kn = [x for x in e if x in pev]
            dup = [x for x in e if x in DUPLICATES and g.loc[DUPLICATES[x], col] in ("STRONG", "PLAUSIBLE")]
            out.append(dict(grade_type=col, grade=gr, events=len(e), periodic_returns=len(kn), other=len(e) - len(kn),
                            duplicate_events=len(dup), periodic_list=" ".join(kn)))
    o = pd.DataFrame(out)
    o.to_csv(os.path.join(T, "table_known_vs_new.csv"), index=False)
    print(o.drop(columns="periodic_list").to_string(index=False))


if __name__ == "__main__":
    main()
