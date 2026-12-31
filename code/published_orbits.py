"""Comparison of fitted candidate orbits with the published orbits of the historical comets.

Run from the repository root:  python3 code/published_orbits.py

For each event of the placebo sample that reaches a PLAUSIBLE-level fit with the recorded
positions (data/derived/placebo_events.csv, real_plaus = 1), and for the STRONG events, the
catalogue's own identification (a published orbit or a known periodic return) is compared with
the orientation of every fitted comet at the fitted return (N-body osculating elements of
data/predicted_returns*.csv).  Published orbits are the JPL SBDB solutions (mostly the parabolic
orbits of the SAO catalogue, from Hasegawa / Marsden-Williams); the JSON replies are cached in
data/raw/sbdb_published/ (fetched 2026-12-31 from https://ssd-api.jpl.nasa.gov/sbdb.api).

Two angles are given: between the orbit poles, and between the perihelion directions.  A fit is
called CONTRADICTED when either angle exceeds 45 deg (a published orbit from naked-eye positions
is uncertain by ~10-20 deg in these angles; 45 deg is a deliberately generous threshold), and when
the fitted comet is a different body from a known periodic return.  The threshold is a stated
choice, not part of the grading rules.

Output: data/derived/published_orbit_comparison.csv
"""
import csv
import glob
import json
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
LIMIT = 45.0

# event -> (identification in the literature, SBDB designation or None, note)
IDS = {
    "E0096": (None, None, "no identification"),
    "E0271": (None, None, "no identification"),
    "E0281": ("C/668 E1", None, "C/668 E1 (no orbit in SBDB)"),
    "E0299": (None, None, "no identification"),
    "E0321": (None, None, "no identification"),
    "E0414": ("1P/Halley", "periodic", "Halley 1066"),
    "E0481": ("C/1264 N1", "C/1264 N1", ""),
    "E0493": ("C/1304 Y1", "C/1304 Y1", ""),
    "E0528": ("12P/Pons-Brooks", "periodic", "12P 1385 (T 1385-11-06)"),
    "E0550": ("C/1449 Y1", "C/1449 Y1", ""),
    "E0556": ("C/1457 T1", None, "no SBDB orbit for the autumn 1457 comet (SBDB C/1457 L1 is the June comet)"),
    "E0576": (None, None, "no identification"),
    "E0608": ("C/1557 T1", "C/1557 T1", ""),
    "E0635": ("C/1596 N1", "C/1596 N1", ""),
    "E0658": ("C/1661 Dec comet", None, "153P passed perihelion 1661-01-27 (E0657); it cannot return in Dec 1661"),
    "E0660": ("C/1665 F1", "C/1665 F1", ""),
    "E0666": ("C/1677 H1", "C/1677 H1", ""),
    "E0675": ("C/1686 R1", "C/1686 R1", ""),
    # STRONG (reviewed) events
    "E0535": ("C/1402 D1", "C/1402 D1", "attributed: C/1743 X1 n=1"),
    "E0575": ("C/1500 H1", "C/1500 H1", "attributed: C/1861 J1 n=1"),
}
# graded fits (comet of the reviewed grade's basis) of events with a published orbit
STRONG_FIT = {"E0535": ("C/1743 X1", 1, 1402.2), "E0575": ("C/1861 J1", 1, 1500.3)}
GRADED = {"E0492": ("C/1304 C1", "C/1939 H1", 1304.1), "E0493": ("C/1304 Y1", "C/1941 B1", 1305.0),
          "E0660": ("C/1665 F1", "C/1846 J1", 1665.2), "E0666": ("C/1677 H1", "C/1987 B2", 1677.3)}


def vec(i, om, w):
    i, om, w = map(math.radians, (i, om, w))
    pole = (math.sin(i) * math.sin(om), -math.sin(i) * math.cos(om), math.cos(i))
    peri = (math.cos(om) * math.cos(w) - math.sin(om) * math.sin(w) * math.cos(i),
            math.sin(om) * math.cos(w) + math.cos(om) * math.sin(w) * math.cos(i),
            math.sin(w) * math.sin(i))
    return pole, peri


def ang(a, b):
    return math.degrees(math.acos(max(-1.0, min(1.0, sum(x * y for x, y in zip(a, b))))))


def published(desig):
    fn = os.path.join(D, "raw", "sbdb_published", desig.replace(" ", "_").replace("/", "_") + ".json")
    j = json.load(open(fn))
    e = {x["name"]: float(x["value"]) for x in j["orbit"]["elements"] if x["value"] is not None}
    return dict(q=e["q"], i=e["i"], om=e["om"], w=e["w"], src=j["orbit"].get("source", ""))


def returns():
    out = {}
    for fn in ("predicted_returns.csv", "predicted_returns_historic.csv"):
        for r in csv.DictReader(open(os.path.join(D, fn), encoding="utf-8")):
            if not r.get("nbody_i") or not r.get("T_nbody_jd"):
                continue
            nm = r["name"].split(" (")[0]
            out.setdefault(nm, []).append(dict(n=int(r["n_back"]), yr=(float(r["T_nbody_jd"]) - 1721057.5) / 365.25,
                                               q=float(r["nbody_q"]), i=float(r["nbody_i"]), om=float(r["nbody_om"]),
                                               w=float(r["nbody_w"])))
    return out


def main():
    RET = returns()
    pe = {r["event"]: r for r in csv.DictReader(open(os.path.join(D, "derived", "placebo_events.csv"), encoding="utf-8"))}
    rows = []
    for ev, (ident, desig, note) in IDS.items():
        if ev in STRONG_FIT:
            fits = [STRONG_FIT[ev]]
        else:
            p = pe.get(ev)
            if not p or p["real_plaus"] != "1":
                continue
            fits = [(c.strip(), None, float(p["year"])) for c in p["real_comets"].split(";") if c.strip()]
        P = published(desig) if desig and desig != "periodic" else None
        for comet, n, yr in fits:
            base = comet.replace("-A", "").replace("-B", "").replace("-C", "").replace("-D", "")
            cand = RET.get(comet) or RET.get(base) or []
            r = (min(cand, key=lambda x: x["n"] == n and -1e9 or abs(x["yr"] - yr)) if n else
                 min(cand, key=lambda x: abs(x["yr"] - yr))) if cand else None
            row = dict(event=ev, year=round(yr, 1), fitted_comet=comet, fitted_return_n=r["n"] if r else "",
                       identification=ident or "", published_orbit=desig or "", note=note)
            if desig == "periodic":
                row.update(verdict="CONTRADICTED (different body from the known periodic return)")
            elif P and r:
                a, b = vec(P["i"], P["om"], P["w"]), vec(r["i"], r["om"], r["w"])
                dp, dq = ang(a[0], b[0]), ang(a[1], b[1])
                row.update(pole_angle=round(dp, 1), perihelion_angle=round(dq, 1), q_pub=P["q"], q_fit=round(r["q"], 3),
                           verdict="CONTRADICTED" if max(dp, dq) > LIMIT else "consistent")
            elif ev == "E0658":
                row.update(verdict="CONTRADICTED (no 153P perihelion in Dec 1661)" if comet.startswith("153P") else "no published orbit")
            else:
                row.update(verdict="no published orbit" if ident else "no identification")
            rows.append(row)
    for ev, (desig, comet, yr) in GRADED.items():
        P = published(desig)
        cand = RET.get(comet, [])
        r = min(cand, key=lambda x: abs(x["yr"] - yr))
        a, b = vec(P["i"], P["om"], P["w"]), vec(r["i"], r["om"], r["w"])
        dp, dq = ang(a[0], b[0]), ang(a[1], b[1])
        rows.append(dict(event=ev, year=yr, fitted_comet=comet, fitted_return_n=r["n"], identification=desig,
                         published_orbit=desig, note="graded fit (reviewed PLAUSIBLE)", pole_angle=round(dp, 1),
                         perihelion_angle=round(dq, 1), q_pub=P["q"], q_fit=round(r["q"], 3),
                         verdict="CONTRADICTED" if max(dp, dq) > LIMIT else "consistent"))
    cols = ["event", "year", "fitted_comet", "fitted_return_n", "identification", "published_orbit", "q_pub", "q_fit",
            "pole_angle", "perihelion_angle", "verdict", "note"]
    with open(os.path.join(D, "derived", "published_orbit_comparison.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['event']} {r['year']:7} {r['fitted_comet'][:14]:14s} vs {r['identification'][:16]:16s} "
              f"pole {r.get('pole_angle', ''):>6} peri {r.get('perihelion_angle', ''):>6}  {r['verdict']}")
    ev = {}
    for r in rows:
        ev.setdefault(r["event"], []).append(r["verdict"].startswith("CONTRADICTED"))
    print("events with a known identification whose every fitted comet is contradicted:",
          sorted(e for e, v in ev.items() if all(v) and (IDS.get(e) or ("x",))[0]))


# match-file sub-events of comets with a published (SBDB) orbit: every row is checked (row_checks)
ROW_EVENTS = {("match-1300-1399.csv", "E1304a"): "C/1304 C1", ("match-1300-1399.csv", "E1304b"): "C/1304 Y1",
              ("match-1400-1499.csv", "E1402"): "C/1402 D1", ("match-fixdates.csv", "FD-1402"): "C/1402 D1",
              ("match-1400-1499.csv", "E1449"): "C/1449 Y1", ("match-1400-1499.csv", "E1468"): "C/1468 S1",
              ("match-1400-1499.csv", "E1500"): "C/1500 H1", ("match-1500-1599.csv", "E1500"): "C/1500 H1",
              ("match-1500-1599.csv", "E1596"): "C/1596 N1", ("match-1600-1700.csv", "E1618a"): "C/1618 W1",
              ("match-1600-1700.csv", "E1618b"): "C/1618 W1", ("match-1600-1700.csv", "E1661"): "C/1661 C1",
              ("match-1600-1700.csv", "E1665"): "C/1665 F1", ("match-1600-1700.csv", "E1677"): "C/1677 H1",
              ("match-1600-1700.csv", "E1686"): "C/1686 R1"}


def row_checks():
    """Pole and perihelion-direction angles between the comet of every match row of ROW_EVENTS (at the
    row's return) and the published orbit; rows above LIMIT are CONTRADICTED and are graded REJECTED
    by grades.rule_grades.  Output: data/derived/row_orbit_check.csv"""
    RET = returns()
    out = []
    for (fn, ev), desig in ROW_EVENTS.items():
        P = published(desig)
        a = vec(P["i"], P["om"], P["w"])
        for m in csv.DictReader(open(os.path.join(D, "matches", fn), encoding="utf-8")):
            if m["event_id"] != ev or not m["comet"].strip():
                continue
            base = m["comet"].split(" (")[0].strip()
            cand = RET.get(base) or RET.get(base.rsplit("-", 1)[0]) or []
            try:
                n = int(m["return_n"])
            except ValueError:
                n = None
            r = [x for x in cand if x["n"] == n] or cand
            if not r:
                continue
            r = r[0] if n is not None else min(r, key=lambda x: abs(x["yr"] - float(m["T_best"].lstrip("+")[:5] or 0)))
            b = vec(r["i"], r["om"], r["w"])
            dp, dq = ang(a[0], b[0]), ang(a[1], b[1])
            out.append(dict(file=fn, event_id=ev, comet=m["comet"], return_n=m["return_n"], T_best=m["T_best"],
                            n_obs=f"{m['n_obs_ok']}/{m['n_obs_total']}", published_orbit=desig, pole_angle=round(dp, 1),
                            perihelion_angle=round(dq, 1), verdict="CONTRADICTED" if max(dp, dq) > LIMIT else "consistent"))
    with open(os.path.join(D, "derived", "row_orbit_check.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(r["event_id"], r["comet"][:22], r["return_n"], r["n_obs"], r["pole_angle"], r["perihelion_angle"], r["verdict"])


if __name__ == "__main__":
    main()
    row_checks()
