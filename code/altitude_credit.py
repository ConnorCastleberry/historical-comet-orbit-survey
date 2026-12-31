"""Dark-sky altitude test of the match rows that meet every STRONG criterion of the rule
grade except the altitude check, in the match files that had no altitude filter.

Run from the repository root:  python3 code/altitude_credit.py

grades._row_rule_grade grants STRONG only to a fit whose altitudes were checked.  The runs
before 1500 had no altitude filter, so a fit there could never be STRONG by rule.  This
script applies the test of altitude_pre1500.test_fit (dark-sky altitude >= 10 deg on at
least min_ok(n) dated sightings and on every satisfied positional sighting) to each such row
at its own comet, return and T_best.  A row that passes is credited with the altitude check.

Output: data/derived/altitude_credit.csv (read by grades.rule_grades)
"""
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import altitude_pre1500 as A  # noqa: E402
import grades as G  # noqa: E402
import uniform_obs as U  # noqa: E402


def main():
    rows = G.load_match_rows()
    ff = G.full_fits(rows)
    pos = G.positional_counts()
    src2ev = {}
    with open(os.path.join(G.ROOT, "data", "comet_records_master.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            src2ev[r["Source file + original id"].split(" : ")[-1].strip()] = r["Event ID"]
    cand = [m for m in rows if m["_file"] not in G.ALT_CHECKED_FILES and m.get("T_best")
            and G._row_rule_grade(m, ff, pos) == "PLAUSIBLE" and G.strong_but_altitude(m, ff, pos)]
    RET, PER = A.load_returns(), A.periodic_passages()
    by_ev = {}
    for r in U.load_records():
        by_ev.setdefault(r["event"], []).append(r)
    out = []
    for m in cand:
        ids = G._expand_ids(m["record_ids"]) or [i for i in re.split(r"[;,|\s]+", m["record_ids"]) if i]
        evs = sorted({src2ev[i] for i in ids if i in src2ev})
        try:
            n = int(m["return_n"])
        except ValueError:
            n = None
        res = []
        for e in evs:
            if e in by_ev:
                t = A.test_fit(e, m["comet"], n, m["T_best"].lstrip("+"), by_ev, RET, PER)
                res.append((e, t))
        tested = [t for _, t in res if t["result"] != "no dated sighting"]   # events with dated sightings
        ok = bool(tested) and all(t["result"] == "pass" for t in tested)
        nod = not tested
        result = "pass" if ok else ("not testable" if nod else "FAIL")
        out.append(dict(file=m["_file"], event_id=m["event_id"], comet=m["comet"], return_n=m["return_n"],
                        T_best=m["T_best"], n_obs=f"{m['n_obs_ok']}/{m['n_obs_total']}", master_events=" ".join(evs),
                        result=result, detail=" ; ".join(f"{e}: {t['result']} {t.get('n_alt_ok', 0)}/{t.get('n_dates', 0)} low={t.get('n_pos_sat_low', 0)} [{t.get('alts', '')}]" for e, t in res)))
        print(out[-1]["file"], out[-1]["event_id"], out[-1]["comet"][:30], out[-1]["T_best"], result, out[-1]["detail"][:160])
    with open(G.ALTCREDIT, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(out[0]) if out else ["file", "event_id", "comet", "T_best", "result"])
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
