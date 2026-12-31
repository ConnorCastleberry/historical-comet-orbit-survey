"""Decision records for the STRONG events (data/strong_cases/).

Since revision 10 the paper's grades are the rule grades (code/grades.py: rule_grades).  One folder per
rule-STRONG event is written to data/strong_cases/<event>_<year>/ from the match row that gives the grade
(rule_main).  The records of the original expert reviews of 676, 1106, 1402, 1500 and 1607 (formerly the
reviewed STRONG events) are kept as annotations in data/strong_cases/review_annotations/ (legacy_main);
the review verdicts are notes, not grades.

Run from the repository root:  python3 code/build_strong_cases.py   (after altitude_pre1500.py)

For each STRONG event this writes data/strong_cases/<event>_<year>/:
  case.yaml        observations as encoded by the grading fit, tolerances, fitted T interval,
                   window fraction, rival orbits tested, altitude result, rule grade, reviewed
                   grade, and the review decision with its reason;
  observations.csv the encoded observations, one row each;
  rivals.csv       every match-file row of the event (all comets tested by the era run);
  README.md        the same in prose.
The observation encodings are transcribed from the review scripts and the era driver, copies of
which are in data/strong_cases/review_sources/ (file names: path in the source project with '/'
replaced by '_').  Those scripts ran in the source project and are not runnable from this
repository as they stand; they are provided as the record of what was done.

Rule grade: the grade from the mechanical rule alone (code/grades.py: rule_grades);
reviewed grade: the published grade (workbook grade plus the altitude rule).
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grades  # noqa: E402

ROOT = grades.ROOT
D = os.path.join(ROOT, "data")
OUT = os.path.join(D, "strong_cases", "review_annotations")
TOP = os.path.join(D, "strong_cases")
SRC = "data/strong_cases/review_sources/"

# observation tuple: (date, site lat/lon, constraint, date tolerance d, other limits, record ids / label)
CASES = [
    dict(
        event="E0285", year=676, title="Comet of 676 (C/676 P1) = C/1743 X1 (de Cheseaux), return n = 3",
        comet="C/1743 X1 (Great comet, de Cheseaux)", n=3,
        review="orbits/historic_leads.md (section 3, C/1743 X1 n=3); Table 3 no. 2 (Findings F02)",
        script=SRC + "orbits_code_historic_events.py (de_cheseaux_676); output " + SRC + "orbits_historic_events.out",
        orientation="N-body osculating elements of return n = 3 (predicted_returns_historic.csv); M1 0.5",
        window="3-sigma window 189-09-24 .. 1258-08-26 (1069 yr)",
        obs=[
            ("0676-08-15", "Rome 41.9N 12.5E", "dawn, east (sky=dawn_east)", 15, "m < 3.5", "west-065: Aug 676, east, very bright"),
            ("0676-09-04", "Chang'an 34.3N 108.9E", "mansion Jing (井), +-3 deg", 0, "m < 4", "cn-tang-013: at Dongjing pointing to Beihe"),
            ("0676-08-25", "Gyeongju 35.8N 129.2E", "asterism Beihe (北河), radius + 8 deg", 15, "m < 4", "korea-japan-044: between Beihe and Jishui"),
            ("0676-10-01", "Chang'an", "asterism Wenchang (文昌), radius + 12 deg", 12, "m < 4", "cn-tang-013: moved NE, swept Zhongtai toward Wenchang"),
            ("0676-10-30", "Chang'an", "date only (last seen, 58 d)", 0, "m < 5.5", "cn-tang-013: last seen about 10-31"),
        ],
        positional=3,
        fit="5/5 satisfied; T 676-11-04.0 .. 11-06.5 (best 11-06.0); 8.5 d of 1069 yr, window fraction 2.2e-5; "
            "secondary solutions at 1071-01 and 282-08 (z 2.4, outside the 1-sigma window)",
        mech="match-500-699.csv E500-45: C/1743 X1 n=3, 5/5, T 676-10-15, window fraction 1.4e-4, KNOWN-CONFIRMED; "
             "no other comet fits the event (1 row)",
        rival_subevents=[("match-500-699.csv", "E500-45")],
        altitude="review: dark-sky altitude 54-69 deg on the four early sightings (2.4 deg on the last, 'last seen'); "
                 "uniform check (altitude_pre1500.py) at T 676-11-05: pass, >= 10 deg on 4/4 dated sightings",
        decision="STRONG",
        reason="Meets every criterion of the rule once the review's altitude check is included (the 500-699 era run had "
               "no altitude filter, so the mechanical row could not be STRONG): >= 3 independent positions, window "
               "fraction < 1e-3, literature link (Meyer and Kronk 2025, T 676 Nov 4) confirmed with no rival orbit.",
    ),
    dict(
        event="E0431", year=1106, title="Great Comet of 1106 (X/1106 C1) as a Kreutz sungrazer",
        comet="Kreutz sungrazer (orbit of C/1843 D1 used for the tests; also C/1882 R1-B, R1-C, C/1965 S1-A)", n=1,
        review="leads/kreutz.md (summary table and evidence table, E1106); Table 3 no. 9 (Findings F09)",
        script=SRC + "leads_code_kreutz_lead.py (E1106 observation set)",
        orientation="N-body osculating elements of each Kreutz member (predicted_returns.csv); all members have nearly "
                    "the same orientation, so geometry cannot tell them apart",
        window="C/1843 D1 n=1: 3-sigma window 1054 .. 1614",
        obs=[
            ("1105-12-25", "Baghdad 33.3N 44.4E", "dusk, west", 15, "m < 6", "review label: Baghdad dusk W"),
            ("1106-02-09", "Kaesong 37.97N 126.55E", "dusk, west", 0, "m < 6", "review label: Korea dusk SW"),
            ("1106-02-10", "Kaifeng 34.8N 114.3E", "mansion Kui (奎) +- 8 deg, dusk west", 0, "m < 6", "review label: Song Kui dusk W"),
            ("1106-02-13", "Armenia/Edessa 37.2N 38.8E", "dusk, west", 0, "m < 6", "review label: Armenia dusk SW"),
            ("1106-02-16", "England 51.5N 1.0W", "dusk, west", 0, "m < 6", "review label: England dusk SW"),
            ("1106-02-06", "Thang Long 21.03N 105.85E", "dusk, west", 5, "m < 6", "review label: Dai Viet dusk W"),
        ],
        positional=1,
        fit="minimum 5 of 6 required; 6/6 satisfied for every Kreutz orientation tested: T 1106-01-21 .. 02-03 (best 01-27); secondary T 03-03 .. 03-09 "
            "with 5/6. Mechanical row (match-1100-1199.csv E1106): C/1843 D1 6/6, T 1106-01-27, window fraction 3e-5 to 1e-4.",
        mech="match-1100-1199.csv E1106: C/1843 D1 n=1-3 and C/1882 R1-B 6/6 (KNOWN-CONFIRMED); C/1911 O1 and C/1939 H1 5/6",
        rival_subevents=[("match-1100-1199.csv", "E1106")],
        altitude="uniform check at T 1106-01-27 with C/1843 D1: pass, >= 10 deg on 5/6 dated sightings (8 deg on 02-09)",
        decision="DOWNGRADED 2026-12-30: STRONG by the original review -> PLAUSIBLE (reviewed exception; rule grade WEAK)",
        reason="One positional observation (Kui) plus five dated dusk-west sightings in eleven cultures; the rule requires "
               "three positional observations. The original review graded the event strong as a Kreutz sungrazer because "
               "the six dusk constraints fix T to two weeks for any Kreutz orientation and the association is established "
               "in the literature (Marsden 1967; Hasegawa and Nakano 2001; Sekanina 2025). Scanning the review encoding "
               "against every library comet (code/strong_rivals.py) found seven other comets fitting all six sightings, "
               "three of them outside the Kreutz group (C/1743 X1, C/1854 R1, C/1911 O1). The fit is therefore consistent "
               "with, but does not discriminate for, a Kreutz comet; the author downgraded the reviewed grade to PLAUSIBLE "
               "and reports it as an explicit exception to the rule grade (code/grades.py: REVIEW_EXCEPTIONS).",
    ),
    dict(
        event="E0535", year=1402, title="Great Comet of 1402 (C/1402 D1) = C/1743 X1 (de Cheseaux), return n = 1",
        comet="C/1743 X1 (Great comet, de Cheseaux)", n=1,
        review="orbits/historic_leads.md (section 3, C/1743 X1 n=1); Table 3 no. 1 (Findings F01)",
        script=SRC + "orbits_code_historic_events.py (de_cheseaux_1402); output " + SRC + "orbits_historic_events.out",
        orientation="N-body osculating elements of return n = 1 (predicted_returns_historic.csv); M1 0.5",
        window="3-sigma window 1231-09-06 .. 1585-04-09 (354 yr)",
        obs=[
            ("1402-01-17", "Kyoto 35.0N 135.8E", "dusk, west", 0, "m < 4.5", "korea-japan-192: Kyoto, evening, west"),
            ("1402-02-20", "Seoul 37.6N 127.0E", "mansion Kui (奎) +- 10 deg", 0, "m < 4", "korea-japan-193: east of Kui, rays to the east"),
            ("1402-03-08", "Cairo 30.05N 31.25E", "daylight sighting (brightness only)", 4, "m < -2.5", "arabic-026: early Sha'ban, seen in daylight"),
            ("1402-03-10", "Moscow 55.75N 37.6E", "dusk, west", 6, "m < 3", "rus-slavic-026: March, evening, about 12 d"),
            ("1402-03-15", "Seoul", "date only (still seen)", 0, "m < 4", "korea-japan-194/195: still seen to 03-19"),
        ],
        positional=1,
        fit="5/5 satisfied; T 1402-03-20.0 .. 03-25.0 (best 03-22.5) and a secondary interval 03-10 .. 03-11; 7 d of 354 yr, "
            "window fraction 5.4e-5",
        mech="match-1400-1499.csv E1402 (3 hand-encoded observations) and match-fixdates.csv FD-1402: no comet fits all "
             "observations except C/1911 O1 3/3 in FD-1402 (window fraction 1e-4 to 2e-4); C/1743 X1 was not in the "
             "candidate list of these runs",
        rival_subevents=[("match-1400-1499.csv", "E1402"), ("match-fixdates.csv", "FD-1402")],
        altitude="review: 56, 26, 10, 12 deg on the first four sightings and 3 deg on the last (fading into twilight); "
                 "uniform check at T 1402-03-22.5: pass, >= 10 deg on 5/6 dated sightings",
        decision="STRONG by review (rule grade WEAK)",
        reason="One positional observation (Kui) and four dated directional, daylight or date-only sightings; the rule "
               "requires three positional observations. The review tested de Cheseaux's comet record by record "
               "(the era run had not included it), found all five sightings satisfied in a 7-d interval of a 354-yr "
               "window at z = 0.06 from the N-body prediction, and agreement with the literature T "
               "(Meyer and Kronk 2025, T 1402 Mar 25), which is not independent because the period of C/1743 X1 is taken from the same source. The attribution therefore replaces the mechanical match (C/1911 O1).",
    ),
    dict(
        event="E0575", year=1500, title="Comet of 1500 (C/1500 H1) = C/1861 J1 (Tebbutt), return n = 1",
        comet="C/1861 J1 (Great comet)", n=1,
        review="leads/tebbutt_thatcher_wilk.md (Tebbutt n=1); Table 3 no. 3 (Findings F03)",
        script=SRC + "leads_code_ttw_tebbutt1500.py; output " + SRC + "leads_code_ttw_tebbutt1500.out; altitude " + SRC + "leads_code_ttw_alt_check.out",
        orientation="N-body osculating elements of return n = 1 (q 0.8288, i 85.72, Omega 281.07, omega 330.21); M1 4.0",
        window="3-sigma window 1494-04-02 .. 1504-06-22 (10 yr)",
        obs=[
            ("1500-05-08", "Beijing 39.9N 116.4E", "box RA 300-358, Dec -20..+10 deg (above Leibizhen), dawn", 0, "m < 5.5", "CN 05-08 above Leibizhen, dawn"),
            ("1500-05-18", "Seoul 37.6N 127.0E", "mansion Shi (室), dawn", 0, "m < 5.5", "KR 05-18 in Yingshi, dawn"),
            ("1500-06-17", "Seoul", "circle RA 265.5 Dec +72.1 radius 8 deg (above Nushi, in Ziwei; J2000)", 0, "m < 5.5", "KR 06-17 above Nushi in Ziwei"),
            ("1500-07-01", "Seoul", "date only (still seen)", 0, "m < 6.5", "KR 07-01 still seen"),
        ],
        positional=3,
        fit="4/4 satisfied; T 1500-04-17.0 .. 04-24.0 (best 04-22.0); 7.5 d, i.e. window fraction 2.0e-3 of the 3-sigma "
            "window (1.0e-2 of the 1-sigma window); mechanical rows: 1400-1499 run 3/4 (wf 3.1e-3), 1500-1599 run 3/3 (wf 5.0e-3)",
        mech="match-1400-1499.csv E1500 C/1861 J1 3/4 (wf 3.1e-3); match-1500-1599.csv E1500 C/1861 J1 3/3 (wf 5.0e-3, "
             "KNOWN-CONFIRMED); no other comet fits",
        rival_subevents=[("match-1400-1499.csv", "E1500"), ("match-1500-1599.csv", "E1500")],
        altitude="review: lead_track altitude at Sun -12 deg (ttw_alt_check.out); uniform check at T 1500-04-22: pass, "
                 ">= 10 deg on 14/14 dated sightings",
        decision="STRONG by review (rule grade PLAUSIBLE)",
        reason="Three independent positions, all observations satisfied, altitude passed and no rival orbit, but the "
               "window fraction (2-5e-3) exceeds 1e-3 because the 3-sigma window of the first previous return is only "
               "ten years wide; the review judged the threshold inappropriate for so narrow a window. Literature link: "
               "Hasegawa and Nakano 1995; Branham 2014.",
    ),
    dict(
        event="E0638", year=1607, title="1P/Halley, return of 1607 (n = 5)",
        comet="1P/Halley", n=5,
        review="none (graded by the mechanical rule)",
        script=SRC + "matches_code_match-1600-1700_run.py (event E1607)",
        orientation="N-body passage of 1P/Halley; M1 5.5 (literature, approximate)",
        window="T scanned 1606-09-14 .. 1608-10-25",
        obs=[
            ("1607-09-14", "Seoul 37.57N 126.98E", "asterism Santai (三台), radius + 12 deg", 7, "m < 4", "Korea, 7th month: Santai -> pole -> Langwei"),
            ("1607-09-21", "Beijing 39.9N 116.4E", "mansion Jing (井)", 0, "m < 4", "Ming 09-21 Dongjing"),
            ("1607-09-29", "Seoul", "dusk, west (direction only)", 0, "m < 4", "Korea 09-29 NW at dusk"),
            ("1607-10-04", "Seoul", "circle RA 240, Dec +5, radius 16 deg at 20 h (Tianshi west wall)", 0, "m < 4", "Korea 10-04 Tianshi west wall"),
            ("1607-10-12", "Beijing", "mansion Fang (房) du 5 +- 6", 0, "m < 4", "Ming 10-12 Fang -> Xin"),
            ("1607-10-24", "Seoul", "circle RA 240, Dec +5, radius 16 deg at 20 h (Tianshi west wall, first star)", 0, "m < 4", "Korea 10-24 (star ambiguous)"),
            ("1607-10-26", "Beijing", "dawn, east (direction only)", 0, "m < 4", "Manchu 10-26 east"),
        ],
        positional=4,
        fit="5/7 satisfied (4 independent positions); T 1607-10-24 .. 10-25 (best 10-24.5); window fraction 8.6e-4; failed: "
            "10-24 Tianshi first star (ambiguous) and 10-26 east",
        mech="match-1600-1700.csv E1607: 1P/Halley 5/7, KNOWN-CONFIRMED; no other comet fits the event fully (1 row)",
        rival_subevents=[("match-1600-1700.csv", "E1607")],
        altitude="the 1600-1700 run applied the altitude filter during the scan",
        decision="STRONG (rule)",
        reason="Meets the rule: four independent positions satisfied, altitude filtered, window fraction 8.6e-4 < 1e-3, "
               "literature-confirmed link with no rival orbit fitting completely. Known return of Halley.",
    ),
]


def yq(s):
    s = str(s)
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def legacy_main():
    rec, ev = grades.rule_grades()
    pub = {}
    with open(os.path.join(D, "derived", "event_grades.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            pub[r["Event ID"]] = r["reviewed_grade"]
    alt = {}
    with open(os.path.join(D, "derived", "altitude_pre1500.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            alt[r["event"]] = r
    mrows = {}
    for fn in sorted(os.listdir(os.path.join(D, "matches"))):
        with open(os.path.join(D, "matches", fn), encoding="utf-8") as f:
            for m in csv.DictReader(f):
                mrows.setdefault((fn, m["event_id"]), []).append(m)
    records = {}
    with open(os.path.join(D, "comet_records_master.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            records.setdefault(r["Event ID"], []).append(r)
    index = ["# Review annotations: the events graded STRONG by the original expert reviews", "",
             "These records document the expert reviews of 676, 1106, 1402, 1500 and 1607. Since revision 10 the paper's "
             "grade is the rule grade (column 'Rule grade'); the review verdict is a note. `case.yaml` holds the observations as encoded by the "
             "fit that gives the grade, the tolerances, the fitted T interval, the rival orbits tested, the altitude result, "
             "the rule grade (mechanical rule alone) and the reviewed (published) grade, and the review decision with its "
             "reason. `rivals.csv` lists every comet tested by the era run for the event. Copies of the review scripts, their "
             "outputs and the review notes are in `../review_sources/`.", "",
             "| Event | Year | Attribution | Rule grade (paper grade) | Review verdict (note) |", "|---|---|---|---|---|"]
    for c in CASES:
        e = c["event"]
        d = os.path.join(OUT, f"{e}_{c['year']}")
        os.makedirs(d, exist_ok=True)
        rg, pg = ev.get(e, "NOT TESTED"), pub.get(e, "")
        recs = records.get(e, [])
        with open(os.path.join(d, "observations.csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["date", "site", "constraint", "date_tolerance_days", "other_limits", "record / label"])
            w.writerows(c["obs"])
        rv = []
        for key in c["rival_subevents"]:
            for m in mrows.get(key, []):
                rv.append([key[0], key[1], m["comet"], m["return_n"], m["T_best"], m["T_range_fit"], m["n_obs_ok"],
                           m["n_obs_total"], m["window_fraction"], m["peak_mag"], m["classification"]])
        with open(os.path.join(d, "rivals.csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["match_file", "match_event", "comet", "return_n", "T_best", "T_range_fit", "n_obs_ok", "n_obs_total",
                        "window_fraction", "peak_mag", "classification"])
            w.writerows(rv)
        rr = []
        rp = os.path.join(TOP, "rivals_review_encoding.csv")
        if os.path.exists(rp):
            with open(rp, encoding="utf-8") as f:
                rr = [r for r in csv.DictReader(f) if r["event"].startswith(e)]
        if rr:
            full = sorted({r["comet"].split(" (")[0] for r in rr if r["n_ok"] == r["n_obs"] and r["attributed"] == "0"})
            part = sorted({r["comet"].split(" (")[0] for r in rr if r["n_ok"] != r["n_obs"] and r["attributed"] == "0"})
            rre = (f"review encoding scanned against every library comet (code/strong_rivals.py): other comets fitting all "
                   f"{rr[0]['n_obs']} observations: {', '.join(full) or 'none'}; fitting the minimum {rr[0]['min_ok']} only: "
                   f"{', '.join(part) or 'none'}")
        elif e == "E0638":
            rre = "the era run scanned every candidate comet with this encoding; none other fits"
        else:
            rre = "not run"
        a = alt.get(e)
        ua = (f"{a['result']} at T {a['T']} ({a['comet']}): dark altitude >= 10 deg on {a['n_alt_ok']}/{a['n_dates']} dated "
              f"sightings; per sighting [{a['alts']}]") if a else "not in altitude_pre1500.csv (event after 1500)"
        y = [f"event: {e}", f"year: {c['year']}", f"title: {yq(c['title'])}",
             f"records: {yq(', '.join(r['Master ID'] for r in recs))}",
             f"n_records: {len(recs)}",
             f"attributed_comet: {yq(c['comet'])}", f"return_n: {c['n']}",
             f"orientation: {yq(c['orientation'])}", f"T_window: {yq(c['window'])}",
             "observations_as_encoded:"]
        for o in c["obs"]:
            y.append(f"  - {{date: {yq(o[0])}, site: {yq(o[1])}, constraint: {yq(o[2])}, date_tolerance_days: {o[3]}, "
                     f"limits: {yq(o[4])}, record: {yq(o[5])}}}")
        y += ["tolerances_common: " + yq("elongation >= 15 deg (match.py default); mansion +-3 deg unless stated; asterism "
                                        "radius + slop as stated; dusk/dawn at nautical twilight (Sun -12 deg)"),
              f"independent_positional_observations: {c['positional']}",
              f"fitted_T: {yq(c['fit'])}",
              f"mechanical_match: {yq(c['mech'])}",
              f"rivals_tested: {yq(str(len(rv)) + ' match-file rows, see rivals.csv')}",
              f"rivals_review_encoding: {yq(rre)}",
              f"altitude_review: {yq(c['altitude'])}",
              f"altitude_uniform_rule: {yq(ua)}",
              f"review_record: {yq(c['review'])}",
              f"review_script: {yq(c['script'])}",
              f"rule_grade: {rg}", f"reviewed_grade: {pg}",
              f"decision: {yq(c['decision'])}", f"reason: {yq(c['reason'])}"]
        open(os.path.join(d, "case.yaml"), "w", encoding="utf-8").write("\n".join(y) + "\n")
        md = [f"# {e}: {c['title']}", "",
              f"**Rule grade:** {rg}. **Reviewed (published) grade:** {pg}. **Decision:** {c['decision']}.", "",
              f"**Reason.** {c['reason']}", "",
              f"**Records ({len(recs)}).** " + ", ".join(r["Master ID"] for r in recs), "",
              f"**Orbit.** {c['comet']}, return n = {c['n']}; {c['orientation']}; {c['window']}.", "",
              "**Observations as encoded** (also observations.csv):", "",
              "| Date | Site | Constraint | Date tol. (d) | Limits | Record |", "|---|---|---|---|---|---|"]
        md += [f"| {o[0]} | {o[1]} | {o[2]} | {o[3]} | {o[4]} | {o[5]} |" for o in c["obs"]]
        md += ["", f"**Independent positional observations:** {c['positional']}.", "",
               f"**Fitted T.** {c['fit']}.", "", f"**Mechanical match and rivals.** {c['mech']}. All rows: rivals.csv ({len(rv)} rows).", "",
               f"**Rivals with the review encoding.** {rre}.", "",
               f"**Altitude.** Review: {c['altitude']}. Uniform rule: {ua}.", "",
               f"**Sources.** Review record: {c['review']}. Script: {c['script']}.", ""]
        open(os.path.join(d, "README.md"), "w", encoding="utf-8").write("\n".join(md))
        index.append(f"| [{e}]({e}_{c['year']}/README.md) | {c['year']} | {c['comet']}, n = {c['n']} | {rg} | {pg} |")
    index += ["", "Rule grades for all events and records: data/derived/event_grades.csv (columns reviewed_grade, rule_grade) "
              "and data/derived/table_rule_vs_reviewed_records.csv; reviewed outcomes with both grades: "
              "data/derived/table_graded_outcomes.csv."]
    open(os.path.join(OUT, "README.md"), "w", encoding="utf-8").write("\n".join(index) + "\n")
    print("\n".join(index))


def rule_main():
    """One folder per rule-STRONG event, from the match row(s) graded STRONG."""
    rows = grades.load_match_rows()
    ff = grades.full_fits(rows)
    pos, altc, orb = grades.positional_counts(), grades.altitude_credit(), grades.orbit_contradictions()
    rec, ev = grades.rule_grades()
    src2 = {}
    records = {}
    with open(os.path.join(D, "comet_records_master.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            src2[r["Source file + original id"].split(" : ")[-1].strip()] = r["Event ID"]
            records.setdefault(r["Event ID"], []).append(r)
    years = {}
    with open(os.path.join(D, "derived", "event_grades.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            years[r["Event ID"]] = (float(r["First year (number)"] or "nan"), r["reviewed_grade"])
    altrows = {}
    if os.path.exists(grades.ALTCREDIT):
        with open(grades.ALTCREDIT, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                altrows[(r["file"], r["event_id"], r["comet"], r["T_best"])] = r
    ann = {n.split("_")[0]: n for n in os.listdir(OUT) if n.startswith("E")}
    best = {}
    for m in rows:
        if grades._row_rule_grade(m, ff, pos, altc, orb=orb) != "STRONG":
            continue
        ids = grades._expand_ids(m.get("record_ids", "")) or [i for i in m.get("record_ids", "").replace(";", ",").split(",") if i.strip()]
        for e in {src2.get(i.strip()) for i in ids} - {None}:
            if ev.get(e) == "STRONG":
                best.setdefault(e, []).append(m)
    index = ["# STRONG events (rule grades): decision records", "",
             "One folder per event graded STRONG by the rule of Section 4 (the paper's grades since revision 10): "
             "`case.yaml` (the match row(s) giving the grade, positional count, window fraction, rival comets of the "
             "sub-event, altitude result), `observations.csv` (the observations of the era run as recorded in the match "
             "file), `rivals.csv` (every match-file row of the sub-event) and README.md. Records of the original expert "
             "reviews are kept as annotations in `review_annotations/`; their verdicts are notes, not grades.", "",
             "| Event | Year | Comet (return) | Observations satisfied | Window fraction | Literature link? | Review note |",
             "|---|---|---|---|---|---|---|"]
    for e in sorted(best, key=lambda x: years[x][0]):
        ms = sorted(best[e], key=lambda m: (-float(m["n_obs_ok"] or 0), float(m["window_fraction"] or 1)))
        m = ms[0]
        yr = int(round(years[e][0] - 0.5)) if years[e][0] > 0 else int(years[e][0])
        d = os.path.join(TOP, f"{e}_{yr}")
        os.makedirs(d, exist_ok=True)
        sub = [x for x in rows if x["_file"] == m["_file"] and x["event_id"] == m["event_id"]]
        with open(os.path.join(d, "rivals.csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["match_file", "match_event", "comet", "return_n", "T_best", "T_range_fit", "n_obs_ok", "n_obs_total",
                        "window_fraction", "classification", "rule_grade_of_row"])
            for x in sub:
                w.writerow([x["_file"], x["event_id"], x["comet"], x["return_n"], x["T_best"], x.get("T_range_fit", ""),
                            x["n_obs_ok"], x["n_obs_total"], x["window_fraction"], x["classification"],
                            grades._row_rule_grade(x, ff, pos, altc, orb=orb)])
        obs = [o.strip() for o in m["positions_used"].replace(";", "|").split("|") if o.strip()]
        with open(os.path.join(d, "observations.csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["observation (as recorded in the match file)"])
            w.writerows([[o] for o in obs])
        nonpos = pos.get((m["_file"], m["event_id"]))
        a = altrows.get((m["_file"], m["event_id"], m["comet"], m["T_best"]))
        alt = ("era run with altitude filter" if m["_file"] in grades.ALT_CHECKED_FILES else
               (f"altitude_credit.py: {a['result']} ({a['detail'][:200]})" if a else "altitude stated in the match notes"))
        others = sorted(ff.get((m["_file"], m["event_id"]), set()) - {m["comet"].split(" (")[0]})
        known = "yes (" + m.get("literature_ref", "")[:80] + ")" if m["classification"] == "KNOWN-CONFIRMED" else "no"
        note = years[e][1] + (f"; review record: review_annotations/{ann[e]}/" if e in ann else "")
        recs = records.get(e, [])
        y = [f"event: {e}", f"year: {yr}", f"grade: STRONG", f"records: {yq(', '.join(r['Master ID'] for r in recs))}",
             f"match_file: {m['_file']}", f"match_event: {m['event_id']}", f"comet: {yq(m['comet'])}",
             f"return_n: {yq(m['return_n'])}", f"T_best: {yq(m['T_best'])}", f"T_range_fit: {yq(m.get('T_range_fit', ''))}",
             f"observations_satisfied: {yq(m['n_obs_ok'] + '/' + m['n_obs_total'])}",
             f"non_positional_observations: {yq('' if nonpos is None else nonpos)}",
             f"window_fraction: {yq(m['window_fraction'])}", f"classification: {m['classification']}",
             f"literature: {yq(m.get('literature_ref', ''))}",
             f"other_comets_fitting_completely: {yq(', '.join(others) or 'none')}", f"altitude: {yq(alt)}",
             f"review_note: {yq(note)}"]
        open(os.path.join(d, "case.yaml"), "w", encoding="utf-8").write("\n".join(y) + "\n")
        md = [f"# {e} ({yr}): {m['comet']}, return n = {m['return_n']}", "",
              f"**Grade:** STRONG (rule). **Review note:** {note}.", "",
              f"**Fit.** {m['_file']} {m['event_id']}: {m['n_obs_ok']}/{m['n_obs_total']} observations satisfied at T {m['T_best']}; "
              f"window fraction {m['window_fraction']}; classification {m['classification']}; other comets fitting completely: "
              f"{', '.join(others) or 'none'}.", "", f"**Altitude.** {alt}.", "",
              f"**Literature.** {m.get('literature_ref', '') or 'none'}.", "",
              f"**Records ({len(recs)}).** " + ", ".join(r["Master ID"] for r in recs), "",
              "**Observations** (observations.csv): " + " | ".join(obs), "",
              f"All rows of the sub-event with their rule grades: rivals.csv ({len(sub)} rows).", ""]
        open(os.path.join(d, "README.md"), "w", encoding="utf-8").write("\n".join(md))
        index.append(f"| [{e}]({e}_{yr}/README.md) | {yr} | {m['comet'].split(' (')[0]} (n = {m['return_n']}) | "
                     f"{m['n_obs_ok']}/{m['n_obs_total']} | {m['window_fraction']} | {known.split(' (')[0]} | {years[e][1]} |")
    index += ["", "Review annotations (original expert reviews of the formerly reviewed-STRONG events, and of 1106): "
              "[review_annotations/](review_annotations/README.md).", "",
              "Grades of all events and records: data/derived/event_grades.csv (grade = rule_grade; reviewed_grade is the "
              "review note) and data/derived/table_rule_vs_reviewed_records.csv."]
    open(os.path.join(TOP, "README.md"), "w", encoding="utf-8").write("\n".join(index) + "\n")
    print("\n".join(index))


def main():
    legacy_main()
    rule_main()


if __name__ == "__main__":
    main()
