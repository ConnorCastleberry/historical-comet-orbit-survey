"""Uniform dark-sky altitude check of the STRONG and PLAUSIBLE events before 1501
(the runs up to 1499 and the 1500 event, which was matched in the 1400-1499 run).

Run from the repository root:  python3 code/altitude_pre1500.py

The match runs before 1500 had no altitude filter.  Here every STRONG or
PLAUSIBLE event whose first record is earlier than 1501 is re-examined at the
fit that gives it its grade (the mechanical match row named in the record's
"Strict basis", or the comet and T of the review verdict).  For every dated
record of the event (day or month precision; daylight sightings excluded) the
comet's position of date is computed at that T, and the maximum altitude is
found over the part of the night in which the Sun is below -12 deg (nautical
twilight; dawn and dusk records are restricted to the morning or evening half
of the night).  The position test of uniform_obs.py is applied to the records
that name a mansion or asterism.

A fit passes if (a) no satisfied positional observation has a dark-sky altitude
below 10 deg (the rule of the 1500-1700 runs) and (b) at least min_ok(n) of the
n dated sightings have a dark-sky altitude of 10 deg or more, with the min_ok rule
of the scan (all if n <= 2, else max(2, ceil(0.6 n))).  A meridian-only
check (90 - |lat - dec| >= 10, as used in the 1500-1700 runs) is also given.

Orientation: the N-body osculating elements of predicted_returns*.csv for the
return in question; for 1P, 55P and 12P the elements of the nearest N-body
passage (integrated here with nbody.py and cached in
data/derived/periodic_passages.json).

Outputs: data/derived/altitude_pre1500.csv, data/derived/altitude_pre1500.txt
"""
import csv
import json
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import astro  # noqa: E402
import uniform_obs as U  # noqa: E402

D = U.DATA
OUT = os.path.join(D, "derived")

# review verdicts (data release, Findings sheet): event -> (comet, return n, T)
REVIEW = {
    "F01": ("C/1743 X1 (Great comet, de Cheseaux)", 1, "1402-03-22.5"),
    "F02": ("C/1743 X1 (Great comet, de Cheseaux)", 3, "0676-11-05.0"),
    "F03": ("C/1861 J1 (Great comet)", 1, "1500-04-22.0"),
    "F04": ("C/1861 J1 (Great comet)", 2, "1110-05-16.0"),     # return n = 2 (Table 3); N-body elements of n = 2, T of the review
    "F05": ("C/1743 X1 (Great comet, de Cheseaux)", 2, None),   # T per event, below
    "F07": ("C/1807 R1 (Great comet)", 1, "0149-09-23.0"),
    "F08": ("C/1858 L1 (Donati)", 1, "-109-07-28.0"),
    "F09": ("C/1843 D1 (Great March comet)", 1, "1106-01-27.0"),  # any Kreutz orientation; C/1843 D1 used
    "F13": ("153P/Ikeya-Zhang", 2, "1273-02-05.0"),
}
F05_T = {"E0393": "1032-08-20.0", "E0396": "1034-10-13.0"}


def load_returns():
    el = {}
    for fn in ("predicted_returns.csv", "predicted_returns_historic.csv"):
        with open(os.path.join(D, fn), encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if not r.get("nbody_q") or not r.get("nbody_P_osc_y"):
                    continue
                P = float(r["nbody_P_osc_y"]); q = float(r["nbody_q"])
                el[(r["name"], int(r["n_back"]))] = dict(name=r["name"], q=q, e=1 - q / P ** (2 / 3), i=float(r["nbody_i"]),
                                                         om=float(r["nbody_om"]), w=float(r["nbody_w"]),
                                                         M1=float(r["M1"] or 6))
    return el


def periodic_passages():
    path = os.path.join(OUT, "periodic_passages.json")
    if os.path.exists(path):
        return json.load(open(path))
    import match
    import nbody
    out = {}
    for nm, stop in (("1P/Halley", "-300-01-01"), ("55P/Tempel-Tuttle", "1300-01-01"), ("12P/Pons-Brooks", "1300-01-01")):
        c = match.load_comet(nm)
        el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c["epoch"])
        ps = nbody.integrate_back(el, astro.parse_date(stop), max_passages=40)[0]
        out[nm] = dict(M1=c["M1"], passages=ps)
        print("integrated", nm, len(ps), "passages", flush=True)
    json.dump(out, open(path, "w"), indent=0)
    return out


def elements_for(comet, n, T, RET, PER):
    base = re.sub(r"\s*\[.*", "", comet).strip()
    for k, v in PER.items():
        if base.startswith(k.split("/")[0] + "/"):
            p = min(v["passages"], key=lambda x: abs(x["T"] - T))
            return dict(name=k, q=p["q"], e=p["e"], i=p["i"], om=p["om"], w=p["w"], M1=v["M1"]), f"N-body passage {astro.fmt_jd(p['T'])}"
    for (nm, nn), e in RET.items():
        if nm == base and nn == n:
            return e, f"predicted_returns n={n}"
    cand = [(nn, e) for (nm, nn), e in RET.items() if nm == base]
    if cand:
        nn, e = min(cand, key=lambda x: abs(x[0] - (n or 1)))
        return e, f"predicted_returns n={nn} (nearest)"
    import match
    for fn in ("elements_historic.csv", "elements.csv"):
        try:
            c = match.load_comet(base, path=os.path.join(D, fn))
            return dict(name=c["name"], q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], M1=c["M1"]), f"{fn} (fixed orientation)"
        except KeyError:
            pass
    return None, "no elements"


def match_row(basis):
    m = re.match(r"(.+?): \d+/\d+ obs ok.*\[(match-[^ ]+\.csv) ([^\]]+)\]", basis)
    if not m:
        return None
    comet, fn, ev = m.group(1).strip(), m.group(2), m.group(3).strip()
    rows = [r for r in csv.DictReader(open(os.path.join(D, "matches", fn), encoding="utf-8"))
            if r["event_id"] == ev and r["comet"].startswith(comet[:12]) and r.get("T_best")]
    if not rows:
        return None
    r = max(rows, key=lambda r: (float(r["n_obs_ok"] or 0), -float(r["window_fraction"] or 1)))
    try:
        n = int(r["return_n"])
    except ValueError:
        n = None
    return comet, n, r["T_best"].lstrip("+"), f"{fn} {ev}"


def test_fit(eid, comet, n, T, by_ev, RET, PER):
    Tj = astro.parse_date(T)
    c, how = elements_for(comet, n, Tj, RET, PER)
    if c is None:
        return dict(result="no elements", orientation=how)
    seen, alts, nalt, npos, nsat, nlow, nmer = set(), [], 0, 0, 0, 0, 0
    for r in sorted(by_ev[eid], key=lambda r: r["date"]):
        if r["tol"] is None or r["tod"] in ("day", "night; day", "dusk; day", "dawn; day"):
            continue
        tod = r["sky"]
        key = (r["date"], r["pos"])
        if key in seen:
            continue
        seen.add(key)
        jd0 = astro.parse_date(r["date"])
        best = None
        for dj in (np.arange(-r["tol"], r["tol"] + 1e-9, U.MONTH_STEP) if r["tol"] else [0.0]):
            jd = jd0 + dj + (21.0 - r["lon"] / 15.0) / 24.0
            g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], np.array([Tj]), float(astro.ut_to_tt(jd)))
            alt = U.dark_max_alt(float(g["ra_date"][0]), float(g["dec_date"][0]), g["sun_ra_date"], g["sun_dec_date"],
                                 r["lat"], -12.0, tod)
            mag = float(astro.comet_magnitude(c["M1"], g["r"], g["delta"])[0])
            sat = False
            if r["pos"] is not None:
                geo = dict(ra=g["ra_date"][None, :], dec=g["dec_date"][None, :], jd=np.array([jd]))
                sat = bool(U.pos_ok(geo, r["pos"])[0, 0]) and g["elong"][0] >= 15 and mag <= 4
            mer = 90 - abs(r["lat"] - float(g["dec_date"][0]))
            score = (sat, alt)
            if best is None or score > best[0]:
                best = (score, alt, sat, mer)
        _, alt, sat, mer = best
        alts.append(f"{r['date']}{'*' if r['pos'] else ''}:{alt:.0f}")
        nalt += alt >= 10
        if r["pos"] is not None:
            npos += 1; nsat += sat
            nlow += sat and alt < 10
            nmer += sat and mer < 10
    nd = len(alts)
    ok = nlow == 0 and nd > 0 and nalt >= U.min_ok_for(nd)
    res = "no dated sighting" if nd == 0 else ("pass" if ok else "FAIL")
    return dict(orientation=how, n_dates=nd, n_alt_ok=nalt, n_pos=npos, n_pos_sat=nsat, n_pos_sat_low=nlow,
                meridian_fail=nmer, alts=" ".join(alts), result=res)


def main():
    RET = load_returns()
    PER = periodic_passages()
    recs = U.load_records()
    by_ev = {}
    for r in recs:
        by_ev.setdefault(r["event"], []).append(r)
    import pandas as pd
    ev = pd.read_excel(os.path.join(D, "comet_records_master.xlsx"), "Events")
    sel = ev[ev["Strict classification"].astype(str).str.match("STRONG|PLAUSIBLE") & (ev["First year (number)"] < 1501)]
    rows, lines = [], []
    for _, e in sel.iterrows():
        eid, grade = e["Event ID"], str(e["Strict classification"])
        rr = [r for r in by_ev.get(eid, []) if r["strict"] and r["strict"].split(" ")[0] == grade.split(" ")[0]]
        bases = [r["basis"] for r in rr]
        basis = max(sorted(set(bases)), key=bases.count) if bases else ""  # deterministic on ties
        fm = re.match(r"lead verdict (F\d+)", basis)
        src = None
        if fm and fm.group(1) in REVIEW:
            comet, n, T = REVIEW[fm.group(1)]
            T = T or F05_T.get(eid)
            src = (comet, n, T, f"review {fm.group(1)}")
        elif not fm:
            src = match_row(basis)
        if src is None:
            rows.append(dict(event=eid, grade=grade, year=e["First year (number)"], source=basis[:60], comet="", T="",
                             n_dates=0, n_alt_ok=0, n_pos=0, n_pos_sat=0, n_pos_sat_low=0, meridian_fail=0,
                             alts="", alt_fit="", result="not testable (no orbit)"))
            continue
        comet, n, T, srcl = src
        r0 = test_fit(eid, comet, n, T, by_ev, RET, PER)
        r0.update(event=eid, grade=grade, year=e["First year (number)"], source=srcl, comet=comet, T=T, alt_fit="")
        if r0["result"] == "FAIL" and not srcl.startswith("review"):
            fn, mev = srcl.split(" ", 1)
            for x in csv.DictReader(open(os.path.join(D, "matches", fn), encoding="utf-8")):
                if x["event_id"] != mev or not x["comet"] or float(x["n_obs_ok"] or 0) < 3 or not x.get("T_best"):
                    continue
                if re.search(r"\bWEAK\b|no position|very weak|direction only|date only", x.get("notes", "")):
                    continue
                try:
                    nn = int(x["return_n"])
                except ValueError:
                    nn = None
                ra = test_fit(eid, x["comet"], nn, x["T_best"].lstrip("+"), by_ev, RET, PER)
                if ra["result"] == "pass":
                    r0["alt_fit"] = f"{x['comet']} n={x['return_n']} T {x['T_best']} passes"
                    r0["result"] = "FAIL (grade kept via other fit)"
                    break
        rows.append(r0)
    cols = ["event", "grade", "year", "source", "comet", "T", "orientation", "n_dates", "n_alt_ok", "n_pos", "n_pos_sat",
            "n_pos_sat_low", "meridian_fail", "result", "alt_fit", "alts"]
    with open(os.path.join(OUT, "altitude_pre1500.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    for g in ("STRONG", "PLAUSIBLE"):
        s = [r for r in rows if r["grade"].startswith(g)]
        lines.append(f"{g}: {len(s)} events before 1501; pass {sum(r['result'] == 'pass' for r in s)}, "
                     f"fail {sum(r['result'] == 'FAIL' for r in s)} (plus {sum(r['result'].startswith('FAIL (') for r in s)} whose graded fit fails but another fit of >= 3 observations passes), not testable {sum(r['result'].startswith('no') or r['result'].startswith('not') for r in s)} (no orbit or no dated sighting); "
                     f"meridian-only check fails for {sum(1 for r in s if r.get('meridian_fail'))}")
    lines += [f"  {r['event']} {r['grade'][:9]:9s} {str(r.get('comet', ''))[:28]:28s} T {r.get('T', '')}: {r['result']}; "
              f"dark alt >= 10 on {r.get('n_alt_ok', 0)}/{r.get('n_dates', 0)} dates; satisfied positions below 10 deg: {r.get('n_pos_sat_low', 0)}"
              f" [{r.get('alts', '')}]" + (f" -> {r['alt_fit']}" if r.get("alt_fit") else "") for r in rows]
    txt = "\n".join(lines)
    open(os.path.join(OUT, "altitude_pre1500.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
