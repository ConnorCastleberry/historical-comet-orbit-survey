"""Rival orbits for the review encodings of the STRONG events (data/strong_cases/).

Run from the repository root:  python3 code/strong_rivals.py

The reviews of 676, 1106, 1402 and 1500 tested the attributed comet with a hand encoding of the
records (transcribed in data/strong_cases/*/observations.csv from the scripts in
data/strong_cases/review_sources/).  Here the same encodings are scanned against EVERY
non-periodic comet of the library (SBDB and historic orbits) whose N-body 3-sigma window overlaps
the event dates within a year, with the N-body osculating orientation of that return, T scanned
over the window intersected with the event dates +- 365 d (step 2 d, refined), as in the era runs.
The 1607 event is not repeated: its era run already scanned all candidate comets with the same
encoding.  Output: data/strong_cases/rivals_review_encoding.csv and a summary on stdout.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import astro  # noqa: E402
import match  # noqa: E402
from match import Observation as O  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data")
KAIFENG = dict(lat=34.8, lon=114.3); KAESONG = dict(lat=37.97, lon=126.55); BAGHDAD = dict(lat=33.3, lon=44.4)
ENGLAND = dict(lat=51.5, lon=-1.0); ARMENIA = dict(lat=37.2, lon=38.8); THANGLONG = dict(lat=21.03, lon=105.85)
CHA = dict(lat=34.3, lon=108.9); SEO = dict(lat=37.6, lon=127.0); KYO = dict(lat=35.0, lon=135.8)
CAI = dict(lat=30.05, lon=31.25); MOS = dict(lat=55.75, lon=37.6); GYE = dict(lat=35.8, lon=129.2)
ROM = dict(lat=41.9, lon=12.5); BJ = dict(lat=39.9, lon=116.4)

EVENTS = {
    "E0285 676 (C/1743 X1 n=3)": (lambda: [
        O("0676-08-15", **ROM, sky="dawn_east", mag_limit=3.5, date_tol_days=15),
        O("0676-09-04", **CHA, mansion="井"),
        O("0676-08-25", **GYE, asterism="北河", asterism_slop=8, date_tol_days=15),
        O("0676-10-01", **CHA, asterism="文昌", asterism_slop=12, date_tol_days=12),
        O("0676-10-30", **CHA, mag_limit=5.5)], 5, "C/1743 X1"),
    "E0431 1106 (Kreutz)": (lambda: [
        O("1105-12-25", **BAGHDAD, sky="dusk_west", date_tol_days=15, date_step=3, mag_limit=6.0),
        O("1106-02-09", **KAESONG, sky="dusk_west", mag_limit=6.0),
        O("1106-02-10", **KAIFENG, mansion="奎", sky="dusk_west", ra_slop=8, mag_limit=6.0),
        O("1106-02-13", **ARMENIA, sky="dusk_west", mag_limit=6.0),
        O("1106-02-16", **ENGLAND, sky="dusk_west", mag_limit=6.0),
        O("1106-02-06", **THANGLONG, sky="dusk_west", date_tol_days=5, date_step=1, mag_limit=6.0)], 5, "C/1843 D1"),
    "E0535 1402 (C/1743 X1 n=1)": (lambda: [
        O("1402-01-17", **KYO, sky="dusk_west", mag_limit=4.5),
        O("1402-02-20", **SEO, mansion="奎", ra_slop=10, mag_limit=4),
        O("1402-03-08", **CAI, mag_limit=-2.5, date_tol_days=4),
        O("1402-03-10", **MOS, sky="dusk_west", mag_limit=3, date_tol_days=6),
        O("1402-03-15", **SEO, mag_limit=4.0)], 5, "C/1743 X1"),
    "E0575 1500 (C/1861 J1 n=1)": (lambda: [
        O("1500-05-08", **BJ, sky="dawn", ra_range=(300, 358), dec_range=(-20, 10), mag_limit=5.5),
        O("1500-05-18", **SEO, mansion="室", sky="dawn", mag_limit=5.5),
        O("1500-06-17", **SEO, ra=265.5, dec=72.1, radius=8, frame="j2000", mag_limit=5.5),
        O("1500-07-01", **SEO, mag_limit=6.5)], 4, "C/1861 J1"),
}


def candidates():
    out = []
    for fn, hist in (("predicted_returns.csv", False), ("predicted_returns_historic.csv", True)):
        with open(os.path.join(D, fn), encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if not r["win_3sig_lo"] or "before" in r["T_nbody"] or not r["nbody_P_osc_y"] or not r["nbody_q"]:
                    continue
                if r["name"].startswith(("1P/", "12P", "55P", "109")):
                    continue
                P, q = float(r["nbody_P_osc_y"]), float(r["nbody_q"])
                M1 = float(r["M1"]) if r["M1"].strip() else 6.0      # M1 = 0 kept (revision 7)
                c = dict(name=r["name"], q=q, e=1 - q / P ** (2 / 3), i=float(r["nbody_i"]), om=float(r["nbody_om"]),
                         w=float(r["nbody_w"]), M1=M1)
                out.append(dict(c=c, n=int(r["n_back"]), hist=hist, lo=astro.parse_date(r["win_3sig_lo"].lstrip("+")),
                                hi=astro.parse_date(r["win_3sig_hi"].lstrip("+"))))
    return out


def main():
    C = candidates()
    rows = []
    for key, (mk, min_ok, attributed) in EVENTS.items():
        obs = mk()
        jds = [o.jd_ut() for o in obs]
        e0, e1 = min(jds) - 365.25, max(jds) + 365.25
        ntest, fits = 0, []
        for cd in C:
            lo, hi = max(e0, cd["lo"]), min(e1, cd["hi"])
            if hi <= lo:
                continue
            ntest += 1
            res = match.scan(cd["c"], obs, lo, hi, step=2.0, min_ok=min_ok, max_solutions=10)
            if not res["n_solutions"]:
                continue
            ref = []
            for s in res["solutions"][:3]:
                ref += match.scan(cd["c"], obs, s["T_start"] - 3, s["T_end"] + 3, step=0.25, min_ok=min_ok)["solutions"]
            if not ref:
                continue
            ref.sort(key=lambda s: (-s["n_ok"], s["total_sep"]))
            sb = ref[0]
            wf = res["mask"].sum() * 2.0 / (cd["hi"] - cd["lo"])
            fits.append(sb["n_ok"])
            rows.append(dict(event=key, comet=cd["c"]["name"] + (" [historic]" if cd["hist"] else ""), return_n=cd["n"],
                             T_best=sb["T_best_str"], n_ok=sb["n_ok"], n_obs=len(obs), min_ok=min_ok,
                             window_fraction=f"{wf:.2e}", attributed=int(cd["c"]["name"].startswith(attributed))))
        nfull = sum(1 for r in rows if r["event"] == key and r["n_ok"] == len(obs))
        nfull_other = sum(1 for r in rows if r["event"] == key and r["n_ok"] == len(obs) and not r["attributed"])
        print(f"{key}: {ntest} candidate returns tested; {len(fits)} reach min_ok {min_ok}/{len(obs)}; "
              f"{nfull} fit all {len(obs)} ({nfull_other} other than the attributed comet)")
        for r in rows:
            if r["event"] == key:
                print(f"    {r['comet'][:40]:40s} n={r['return_n']} T {r['T_best']} {r['n_ok']}/{r['n_obs']} wf {r['window_fraction']}")
    with open(os.path.join(D, "strong_cases", "rivals_review_encoding.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ["event", "comet", "return_n", "T_best", "n_ok", "n_obs", "min_ok", "window_fraction", "attributed"])
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
