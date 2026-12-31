"""Sensitivity of the STRONG and PLAUSIBLE fits to the observing tolerances, to
the absolute magnitude, to the orbital orientation, and to non-gravitational
forces.

Run from the repository root:  python3 code/sensitivity_tolerance.py

For every STRONG or PLAUSIBLE event the fit that gives the grade (comet,
return, T; see altitude_pre1500.py) is re-scanned in T (+-120 d around the
fitted T, step 0.5 d) with the uniformly encoded observations of the event
(uniform_obs.py).  The baseline is the paper's specification (elongation
>= 15 deg, m < 4, M1 as catalogued, position tolerance 3 deg).  For each
variant the maximum number of observations satisfied at one T is compared with
the baseline: an event "keeps its fit" if that number does not drop, and keeps
PLAUSIBLE-level if it stays >= 3.  For the STRONG events the number of days of
T satisfying the baseline count, and so the window fraction, is also given.

Orientation (STRONG events): i, Omega and omega are perturbed one at a time by
+-2.5 deg; the change in the satisfied count and in the best T is reported.

Non-gravitational forces: one perihelion passage of each STRONG orbit is
integrated (two-body + Marsden-Sekanina-Yeomans 1973 g(r) model, RK4, from
r = 20 au inbound to 20 au outbound) with A1 = 1e-8 and A2 = 1e-9 au/d^2
(1P: JPL SBDB values A1 = 4.887e-10, A2 = 1.555e-10 au/d^2), and the changes in the osculating
period and orientation are compared with the gravity-only orbit.

Outputs: data/derived/sensitivity_tolerance.csv, sensitivity_orientation.csv,
         sensitivity_summary.txt
"""
import csv
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import astro  # noqa: E402
import uniform_obs as U  # noqa: E402
import altitude_pre1500 as A  # noqa: E402

OUT = os.path.join(U.DATA, "derived")
STEP = 0.5
HALF = 120.0

VARIANTS = [("baseline", {}),
            ("elong 10", dict(min_elong=10.0)), ("elong 20", dict(min_elong=20.0)),
            ("m < 3", dict(mag_limit=3.0)), ("m < 5", dict(mag_limit=5.0)),
            ("M1 - 0.5", dict(dM1=-0.5)), ("M1 + 0.5", dict(dM1=0.5)),
            ("pos tol 1.5", dict(slop=1.5)), ("pos tol 6", dict(slop=6.0))]


def graded_fits():
    """(event, grade, year, comet, n, T, source) for every STRONG/PLAUSIBLE event under the rule grades
    (the paper's grades since revision 10): the match row that gives the event its grade (most
    observations satisfied, then smallest window fraction)."""
    import grades as G
    rows = G.load_match_rows()
    ff = G.full_fits(rows)
    pos, altc, orb = G.positional_counts(), G.altitude_credit(), G.orbit_contradictions()
    _, ev = G.rule_grades()
    src2, year = {}, {}
    with open(os.path.join(U.DATA, "comet_records_master.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            src2[r["Source file + original id"].split(" : ")[-1].strip()] = r["Event ID"]
    with open(os.path.join(U.DATA, "derived", "event_grades.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            year[r["Event ID"]] = float(r["First year (number)"] or "nan")
    best = {}
    for m in rows:
        g = G._row_rule_grade(m, ff, pos, altc, orb=orb)
        if g not in ("STRONG", "PLAUSIBLE") or not m.get("T_best"):
            continue
        ids = G._expand_ids(m.get("record_ids", "")) or [i for i in re.split(r"[;,|\s]+", m.get("record_ids", "")) if i]
        for e in {src2.get(i) for i in ids} - {None}:
            if ev.get(e) != g:
                continue
            key = (-float(m["n_obs_ok"] or 0), float(m["window_fraction"] or 1))
            if e not in best or key < best[e][0]:
                best[e] = (key, m)
    out = []
    for e in sorted(best):
        m = best[e][1]
        try:
            n = int(m["return_n"])
        except ValueError:
            n = None
        out.append((e, ev[e], year.get(e), m["comet"], n, m["T_best"].lstrip("+"), f"{m['_file']} {m['event_id']}"))
    return out


def window_days(comet, n, RET):
    base = re.sub(r"\s*\[.*", "", comet).strip()
    for fn in ("predicted_returns.csv", "predicted_returns_historic.csv"):
        for r in csv.DictReader(open(os.path.join(U.DATA, fn), encoding="utf-8")):
            if r["name"] == base and str(r["n_back"]) == str(n) and r["win_3sig_lo"] and "before" not in r["T_nbody"]:
                return astro.parse_date(r["win_3sig_hi"].lstrip("+")) - astro.parse_date(r["win_3sig_lo"].lstrip("+"))
    return 730.0   # periodic comets: T_nbody +- 365 d, as in the era runs


def count(geo, obs, **kw):
    oks = np.array([U.obs_ok(g, o["pos"], **kw) for g, o in zip(geo, obs)])
    return oks.sum(axis=0)


# ------------------------------------------------------------------ non-gravitational passage
def ng_passage(el, A1, A2, r_lim=20.0):
    """Integrate one perihelion passage from r_lim inbound to r_lim outbound; return
    (Delta P [d], dI, dOmega, domega [deg]) relative to the gravity-only orbit."""
    mu = astro.GM_SUN
    q, e = el["q"], el["e"]
    a = q / (1 - e)
    if r_lim > a * (1 + e) * 0.98:
        r_lim = a * (1 + e) * 0.9
    # time from perihelion at r_lim (elliptic)
    E = math.acos((1 - r_lim / a) / e)
    M = E - e * math.sin(E)
    n = math.sqrt(mu / a ** 3)
    t0 = -M / n
    r0, v0 = astro.elements_to_state(q, e, el["i"], el["om"], el["w"], 0.0, t0, mu=mu)
    alpha, r0g, m_, n_, k_ = 0.1112620426, 2.808, 2.15, 5.093, 4.6142

    def acc(r, v, ng):
        rn = np.linalg.norm(r)
        a_ = -mu * r / rn ** 3
        if ng:
            g = alpha * (rn / r0g) ** (-m_) * (1 + (rn / r0g) ** n_) ** (-k_)
            rh = r / rn
            h = np.cross(r, v); nh = h / np.linalg.norm(h)
            th = np.cross(nh, rh)
            a_ = a_ + g * (A1 * rh + A2 * th)
        return a_

    res = {}
    for ng in (False, True):
        r, v, t = r0.copy(), v0.copy(), t0
        while t < -t0:
            rn = np.linalg.norm(r)
            h = min(0.02 * rn ** 1.5 * 58.1, -t0 - t)
            h = max(h, 1e-6)
            k1v = acc(r, v, ng); k1r = v
            k2v = acc(r + 0.5 * h * k1r, v + 0.5 * h * k1v, ng); k2r = v + 0.5 * h * k1v
            k3v = acc(r + 0.5 * h * k2r, v + 0.5 * h * k2v, ng); k3r = v + 0.5 * h * k2v
            k4v = acc(r + h * k3r, v + h * k3v, ng); k4r = v + h * k3v
            r = r + h / 6 * (k1r + 2 * k2r + 2 * k3r + k4r)
            v = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
            t += h
        x = astro.state_to_elements(r, v, mu=mu, jd=t)
        res[ng] = x
    dP = (res[True]["P_yr"] - res[False]["P_yr"]) * 365.25
    return dP, res[True]["i"] - res[False]["i"], ((res[True]["om"] - res[False]["om"] + 180) % 360) - 180, \
        ((res[True]["w"] - res[False]["w"] + 180) % 360) - 180


def main():
    RET = A.load_returns()
    PER = A.periodic_passages()
    E = U.event_observations(U.load_records())
    fits = graded_fits()
    rows, orows, lines = [], [], []
    for eid, grade, year, comet, n, T, src in fits:
        obs = E.get(eid, [])
        if comet is None or not obs:
            rows.append(dict(event=eid, grade=grade, year=year, comet=comet or "", T=T or "", source=src,
                             n_obs=len(obs), note="not testable (no orbit or no dated positional record)"))
            continue
        Tj = astro.parse_date(T)
        c, how = A.elements_for(comet, n, Tj, RET, PER)
        if c is None:
            rows.append(dict(event=eid, grade=grade, year=year, comet=comet, T=T, source=src, n_obs=len(obs), note="no elements"))
            continue
        grid = np.arange(Tj - HALF, Tj + HALF + STEP / 2, STEP)
        geo = U.precompute(c, obs, grid)
        wdays = window_days(comet, n, RET)
        base = count(geo, obs)
        nb = int(base.max())
        row = dict(event=eid, grade=grade, year=year, comet=comet, T=T, source=src, n_obs=len(obs), orientation=how,
                   base_n_ok=nb)
        for lab, kw in VARIANTS:
            k = count(geo, obs, **kw)
            row[lab] = int(k.max())
            row[lab + " days"] = float((k >= max(nb, 1)).sum() * STEP)
        row["window_days"] = wdays
        rows.append(row)
        if grade.startswith("STRONG"):
            for par in ("i", "om", "w"):
                for d in (-2.5, 2.5):
                    cc = dict(c); cc[par] = c[par] + d
                    g2 = U.precompute(cc, obs, grid)
                    k = count(g2, obs)
                    kb = int(k.max())
                    tb = grid[k == kb]
                    t0b = grid[base == nb]
                    orows.append(dict(event=eid, comet=comet, param=par, delta=d, base_n_ok=nb, n_ok=kb, n_obs=len(obs),
                                      dT_days=float(np.median(tb) - np.median(t0b)) if kb > 0 else float("nan"),
                                      days_ok=float((k >= nb).sum() * STEP), base_days_ok=float((base >= nb).sum() * STEP)))
    # NG estimates for the STRONG orbits
    ng_lines = []
    for eid, grade, year, comet, n, T, src in fits:
        if not grade.startswith("STRONG") or comet is None:
            continue
        c, how = A.elements_for(comet, n, astro.parse_date(T), RET, PER)
        if c["e"] >= 1 or c["q"] < 0.05:   # g(r) is not applicable to sungrazers (q = 0.005 au)
            ng_lines.append(f"  {eid} {comet[:30]}: q {c['q']:.4f} au, the g(r) model does not apply; not computed")
            continue
        A1, A2 = (4.887e-10, 1.555e-10) if comet.startswith("1P") else (1e-8, 1e-9)
        dP, di, dom, dw = ng_passage(c, A1, A2)
        P = (c["q"] / (1 - c["e"])) ** 1.5
        ng_lines.append(f"  {eid} {comet[:30]} (P {P:.0f} yr, q {c['q']:.3f}): A1 {A1:.1e}, A2 {A2:.1e}: Delta P per passage "
                        f"{dP:+.1f} d; Delta i {di:+.4f}, Delta Omega {dom:+.4f}, Delta omega {dw:+.4f} deg")
    cols = ["event", "grade", "year", "comet", "T", "source", "orientation", "n_obs", "base_n_ok"] + \
        [v[0] for v in VARIANTS] + [v[0] + " days" for v in VARIANTS] + ["window_days", "note"]
    with open(os.path.join(OUT, "sensitivity_tolerance.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore"); w.writeheader(); [w.writerow(r) for r in rows]
    with open(os.path.join(OUT, "sensitivity_orientation.csv"), "w", encoding="utf-8", newline="") as f:
        oc = ["event", "comet", "param", "delta", "n_obs", "base_n_ok", "n_ok", "dT_days", "base_days_ok", "days_ok"]
        w = csv.DictWriter(f, oc); w.writeheader(); [w.writerow(r) for r in orows]
    # final grades: PLAUSIBLE events that fail the uniform altitude rule are WEAK (code/grades.py); the csv above
    # keeps their rows with the workbook grade, and the summary below counts them as WEAK, not PLAUSIBLE
    from grades import altitude_downgrades
    down = set(altitude_downgrades())
    from grades import REVIEW_EXCEPTIONS
    for r in rows:
        if r["event"] in down:
            r["grade"] = "WEAK (altitude)"
        if r["event"] in REVIEW_EXCEPTIONS and r["grade"].startswith(REVIEW_EXCEPTIONS[r["event"]][0]):
            r["grade"] = REVIEW_EXCEPTIONS[r["event"]][1] + " (reviewed exception)"
    orows = [o for o in orows if o["event"] not in REVIEW_EXCEPTIONS]
    tested = [r for r in rows if "base_n_ok" in r]
    for g in ("STRONG", "PLAUSIBLE"):
        s = [r for r in tested if r["grade"].startswith(g)]
        s3 = [r for r in s if r["base_n_ok"] >= 3]
        lines.append(f"{g}: {sum(1 for r in rows if r['grade'].startswith(g))} events, {len(s)} testable with the uniform encoding; "
                     f"{len(s3)} reach >= 3 satisfied observations at baseline.")
        for lab, _ in VARIANTS[1:]:
            keep = sum(1 for r in s if r[lab] >= r["base_n_ok"])
            keep3 = sum(1 for r in s3 if r[lab] >= 3)
            lines.append(f"    {lab:12s}: keep fit {keep}/{len(s)}; keep >= 3 satisfied {keep3}/{len(s3)}")
    lines.append("STRONG events, days of T satisfying the baseline count (window fraction = days / window):")
    for r in tested:
        if r["grade"].startswith("STRONG"):
            lines.append(f"  {r['event']} {r['comet'][:28]} base {r['base_n_ok']}/{r['n_obs']} obs: " + ", ".join(
                f"{lab} {r[lab]} ({r[lab + ' days']:.1f} d, wf {r[lab + ' days'] / r['window_days']:.1e})" for lab, _ in VARIANTS))
    lines.append("Orientation +-2.5 deg (STRONG events): satisfied count and shift of the best T")
    for o in orows:
        lines.append(f"  {o['event']} {o['param']:>2s} {o['delta']:+.1f}: {o['n_ok']}/{o['n_obs']} (base {o['base_n_ok']}), dT {o['dT_days']:+.1f} d, "
                     f"days ok {o['days_ok']:.1f} (base {o['base_days_ok']:.1f})")
    lines.append("Non-gravitational forces, one perihelion passage (two-body + g(r) model):")
    lines += ng_lines
    txt = "\n".join(lines)
    open(os.path.join(OUT, "sensitivity_summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
