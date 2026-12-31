"""Final strict grades: the published grades of the catalogue workbook plus the
uniform dark-sky altitude rule for events before 1501 (Sec. 3-4 of the paper).

The match runs before 1500 applied no altitude filter.  code/altitude_pre1500.py
re-tests the graded fit of every STRONG or PLAUSIBLE event before 1501; an event
whose graded fit fails and for which no other fit of >= 3 observations passes
(result "FAIL" in data/derived/altitude_pre1500.csv) is graded WEAK, and so are
its PLAUSIBLE records.  Events that pass, that fail with the graded comet but
pass with another comet ("FAIL (grade kept via other fit)"), or that cannot be
tested keep their grade.  No STRONG event fails.

The rule as stated: an event passes if the dark-sky condition holds at some
perihelion time T within its fitted range (code/altitude_fullrange.py, output
data/derived/altitude_fullrange.out, re-tests the five events that fail at the
graded T).  E0113 (AD 149, C/1807 R1) passes at every fitted T (Aug 31 - Sep 21)
and is therefore not downgraded.  E0054 (110 BC) passes on the catalogued-date
encoding only because Santai is not tested, and E0352 (905) passes only under
its hand encoding; both are kept WEAK on that basis.  607 and 1080 never pass.
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALT = os.path.join(ROOT, "data", "derived", "altitude_pre1500.csv")
# fails at the graded T but passes at fitted T (altitude_fullrange.out): AD 149
FULL_RANGE_PASS = {"E0113"}


# Reviewed exceptions decided by the author after the review encodings were scanned against every
# library comet (code/strong_rivals.py, data/strong_cases/rivals_review_encoding.csv), 2026-12-30:
# E0431, the Great Comet of 1106.  The review had graded it STRONG as a Kreutz sungrazer, but it has
# only one positional observation (rule grade WEAK), and seven other library comets fit all six
# sightings of the review encoding, three of them outside the Kreutz group (C/1743 X1, C/1854 R1,
# C/1911 O1).  The fit is consistent with a Kreutz comet but does not discriminate in its favour, so
# the reviewed grade is PLAUSIBLE, reported as an explicit exception to the rule grade.
REVIEW_EXCEPTIONS = {
    "E0431": ("STRONG", "PLAUSIBLE", "1106: one positional observation; seven rival comets (three non-Kreutz) "
                                     "fit all six sightings; consistent with, not discriminating for, Kreutz"),
}


def apply_review_exceptions(events, grades_):
    """Return grades_ with the REVIEW_EXCEPTIONS applied: element k (grade of events[k]) is replaced
    where the event is listed and the grade equals the 'from' grade."""
    out = list(grades_)
    for k, (e, g) in enumerate(zip(events, grades_)):
        x = REVIEW_EXCEPTIONS.get(e)
        if x and g == x[0]:
            out[k] = x[1]
    return out


def altitude_downgrades(path=ALT):
    """Event IDs downgraded from PLAUSIBLE to WEAK by the altitude rule."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path}: run python3 code/altitude_pre1500.py first")
    with open(path, encoding="utf-8") as f:
        return sorted(r["event"] for r in csv.DictReader(f)
                      if r["result"] == "FAIL" and r["grade"].startswith("PLAUSIBLE")
                      and r["event"] not in FULL_RANGE_PASS)


# ---------------------------------------------------------------------------------------------
# Rule grades: the grade each record and event receives from the mechanical rule alone, i.e. the
# per-row strict classification of the match outputs (the rule of Section 4, as implemented when
# the catalogue was built), WITHOUT the review verdicts (Findings F01-F37) and without the three
# review corrections of individual match rows (1449 Donati, "1265" 153P, June 877 153P).  The
# published ("reviewed") grade is the workbook grade plus the altitude rule above.
import glob
import re
from collections import defaultdict

ALT_CHECKED_FILES = {"match-1500-1599.csv", "match-1600-1700.csv", "match-fixdates.csv"}
THRESH = {"npos": 3, "wf": 1e-3, "rivals": 2}   # thresholds of the rule (Section 4); varied in threshold_sensitivity.py
POSCOUNTS = os.path.join(ROOT, "data", "derived", "positional_counts.csv")
ALTCREDIT = os.path.join(ROOT, "data", "derived", "altitude_credit.csv")
ORBITCHECK = os.path.join(ROOT, "data", "derived", "row_orbit_check.csv")


def orbit_contradictions(path=ORBITCHECK):
    """Match rows whose comet contradicts the published orbit of the historical comet by more than
    45 deg in pole or perihelion direction (code/published_orbits.py: row_checks); graded REJECTED."""
    out = set()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if r["verdict"] == "CONTRADICTED":
                    out.add((r["file"], r["event_id"], r["comet"], r["return_n"], r["T_best"]))
    return out


def positional_counts(path=POSCOUNTS):
    """{(match file, event id): number of non-positional observations in the encoding}.
    Hand-coded for every sub-event that reaches PLAUSIBLE or STRONG on the observation count
    alone (direction-only, date-only and magnitude-only sightings are not positions)."""
    out = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                out[(r["file"], r["event_id"])] = int(r["n_obs_encoded"]) - int(r["n_positions"])
    return out


def altitude_credit(path=ALTCREDIT):
    """{(match file, event id, comet, T_best): result} of the dark-sky altitude test
    (altitude_credit.py) for rows in match files that had no altitude filter."""
    out = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                out[(r["file"], r["event_id"], r["comet"], r["T_best"])] = r["result"]
    return out


def strong_but_altitude(m, full_fit, pos=None):
    """True if the row meets every STRONG criterion except the altitude check."""
    return _row_rule_grade(dict(m, _file="match-1600-1700.csv"),
                           {("match-1600-1700.csv", m.get("event_id", "")): full_fit.get((m["_file"], m.get("event_id", "")), set())},
                           pos, None, alt_override=True) == "STRONG"
RANK = {"STRONG": 0, "PLAUSIBLE": 1, "WEAK": 2, "REJECTED": 3, "NO FIT": 4, "NOT TESTED": 5, "": 6}


def _num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def _expand_ids(s):
    out = []
    for tok in re.split(r"[;,|\s]+", s or ""):
        tok = tok.strip("() ")
        m = re.match(r"^([a-z][a-z0-9-]*?-)(\d{3,4})\.\.(\d{3,4})$", tok)
        if m:
            w = len(m.group(2))
            out += [f"{m.group(1)}{k:0{w}d}" for k in range(int(m.group(2)), int(m.group(3)) + 1)]
        elif re.match(r"^[a-z][a-z0-9]*(?:-[a-z0-9]+)*-\d{3,4}$", tok):
            out.append(tok)
    return out


def _row_rule_grade(m, full_fit, pos=None, altc=None, alt_override=False, orb=None):
    cl = m["classification"]
    if cl == "UNMATCHED" and (_num(m.get("n_obs_total"), 0) == 0 or m.get("notes", "").startswith("not tested:")):
        return "NOT TESTED"   # no observation was scanned (no position, year-only, visibility-only; revision 15)
    if cl == "UNMATCHED" or not m.get("comet"):
        return "NO FIT"
    if cl == "KNOWN-CONTRADICTED":
        return "REJECTED"
    if orb and (m["_file"], m.get("event_id", ""), m.get("comet", ""), m.get("return_n", ""), m.get("T_best", "")) in orb:
        return "REJECTED"
    n_ok = _num(m.get("n_obs_ok"), 0)
    notes = m.get("notes", "")
    wf = _num(m.get("window_fraction"), 1.0)
    pm = re.search(r"(\d+) independent position", notes)
    npos = n_ok
    if pos is not None and (m["_file"], m.get("event_id", "")) in pos:
        npos = max(0.0, n_ok - pos[(m["_file"], m.get("event_id", ""))])   # satisfied positions (lower bound)
    if pm:
        npos = min(npos, float(pm.group(1)))
    if re.search(r"\bWEAK\b|no position|very weak|direction only|date only", notes) or npos < THRESH["npos"]:
        return "WEAK"
    alt = alt_override or m["_file"] in ALT_CHECKED_FILES or bool(re.search(r"altitude|max_alt|dark alt|alt >=|alt>=", notes, re.I))
    if not alt and altc is not None:
        alt = altc.get((m["_file"], m.get("event_id", ""), m.get("comet", ""), m.get("T_best", ""))) == "pass"
    others = len(full_fit.get((m["_file"], m.get("event_id", "")), set()) - {re.sub(r"\s*\(.*", "", m["comet"])})
    full = n_ok >= _num(m.get("n_obs_total"), 99)
    if alt and wf <= THRESH["wf"] and (cl == "KNOWN-CONFIRMED" and others <= THRESH["rivals"] or full and others == 0):
        return "STRONG"
    return "PLAUSIBLE"


# Record ids attached to an encoding whose dates they do not share (found by comparing each record's year
# with the encoding's dates, revision 12).  They describe other apparitions, contributed no position to the
# fit, and are dropped from that encoding's record list; records left without an encoding are NOT TESTED.
STRAY_RECORD_IDS = {
    ("match-1400-1499.csv", "E1402"): {"persian-ottoman-other-016",   # Ibn Iyas, Rabi' II 879 AH = Aug 1474
                                       "persian-ottoman-other-017"},  # al-'Aydarus, 905 AH = 1500 (in E1500)
    ("match-fixdates.csv", "FD-1402"): {"persian-ottoman-other-016", "persian-ottoman-other-017"},
    ("match-1400-1499.csv", "E1433"): {"persian-ottoman-other-018"},  # al-'Aydarus, 985 AH = 1577 (in E1577)
    ("match-fixdates.csv", "FD-1264"): {"persian-ottoman-other-012",  # al-Makin, 379 AH = 989
                                        "persian-ottoman-other-013",  # Bar Hebraeus, reign of Justin I (520)
                                        "persian-ottoman-other-014"},  # Ibn Iyas, 860 AH = 1456
}


def _drop_stray(m):
    bad = STRAY_RECORD_IDS.get((m["_file"], m.get("event_id", "")))
    if bad and m.get("record_ids"):
        toks = []
        for t in re.split(r";", m["record_ids"]):
            ids = _expand_ids(t) if ".." in t else [t]   # ranges such as persian-ottoman-other-012..014
            toks += [i for i in ids if re.sub(r"\(.*", "", i).strip() not in bad]
        m["record_ids"] = ";".join(toks)
    return m


def load_match_rows(root=ROOT):
    rows = []
    for fn in sorted(glob.glob(os.path.join(root, "data", "matches", "match-*.csv"))):
        with open(fn, encoding="utf-8") as f:
            for m in csv.DictReader(f):
                m = {k: (v or "").strip() for k, v in m.items() if k}
                m["_file"] = os.path.basename(fn)
                m["classification"] = m.get("classification", "").upper().replace("_", "-")
                rows.append(_drop_stray(m))
    return rows


def full_fits(rows):
    full_fit = defaultdict(set)
    for m in rows:
        if m["classification"] != "UNMATCHED" and m.get("comet") and _num(m.get("n_obs_total"), 0) > 0 \
                and _num(m.get("n_obs_ok"), 0) >= _num(m.get("n_obs_total"), 0):
            full_fit[(m["_file"], m.get("event_id", ""))].add(re.sub(r"\s*\(.*", "", m["comet"]))
    return full_fit


def rule_grades(root=ROOT, fixed=True):
    """{Master ID: rule grade} for every record, and {Event ID: rule grade} for every event.
    Records without a match row are 'NOT TESTED'.  The altitude rule is applied to the event rule
    grades in the same way as to the published grades (events listed by altitude_downgrades())."""
    rows = load_match_rows(root)
    full_fit = full_fits(rows)
    pos = positional_counts() if fixed else None
    altc = altitude_credit() if fixed else None
    orb = orbit_contradictions() if fixed else None
    by_src = defaultdict(list)
    for m in rows:
        g = _row_rule_grade(m, full_fit, pos, altc, orb=orb)
        for i in _expand_ids(m.get("record_ids", "")) or [i for i in re.split(r"[;,|\s]+", m.get("record_ids", "")) if i]:
            by_src[i].append(g)
    rec, ev, rec_ev = {}, {}, {}
    with open(os.path.join(root, "data", "comet_records_master.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            src = r["Source file + original id"].split(" : ")[-1].strip()
            gs = by_src.get(src, [])
            g = min(gs, key=lambda x: RANK.get(x, 9)) if gs else "NOT TESTED"
            rec[r["Master ID"]] = g
            e = r["Event ID"]
            rec_ev[r["Master ID"]] = e
            if e and g != "NOT TESTED":
                if e not in ev or RANK[g] < RANK[ev[e]]:
                    ev[e] = g
    down = set(altitude_downgrades())
    for e in down:
        if ev.get(e) == "PLAUSIBLE":
            ev[e] = "WEAK"
    for mid, e in rec_ev.items():
        if e in down and rec[mid] == "PLAUSIBLE":
            rec[mid] = "WEAK"
    return rec, ev


def graded_fits(root=ROOT):
    """{Event ID: set of comets} -- the comets of the match rows that give each STRONG or PLAUSIBLE event its
    rule grade (used to classify events as periodic returns or not by the fit that grades them)."""
    rows = load_match_rows(root)
    full_fit = full_fits(rows)
    pos, altc, orb = positional_counts(), altitude_credit(), orbit_contradictions()
    _, ev = rule_grades(root)
    src2ev = {}
    with open(os.path.join(root, "data", "comet_records_master.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            src2ev[r["Source file + original id"].split(" : ")[-1].strip()] = r["Event ID"]
    out = defaultdict(set)
    for m in rows:
        g = _row_rule_grade(m, full_fit, pos, altc, orb=orb)
        if g not in ("STRONG", "PLAUSIBLE"):
            continue
        for i in _expand_ids(m.get("record_ids", "")):
            e = src2ev.get(i)
            if e and ev.get(e) == g:
                out[e].add(re.sub(r"\s*\(.*", "", m["comet"]))
    return dict(out)

