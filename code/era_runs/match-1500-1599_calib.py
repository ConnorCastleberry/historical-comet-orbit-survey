"""Calibration + spot checks for match-1500-1599 (run: python3 -I this.py)."""
import sys, os, csv, numpy as np
sys.path.insert(0, "/mnt/project-files/comets/orbits/code"); os.chdir("/mnt/project-files/comets/orbits/code")
import astro, match, mansions
from match import Observation as O, scan, diagnose, evaluate_obs
BJ = dict(lat=39.9, lon=116.4)
# C/1577 V1, Marsden catalogue (B1950): T 1577 Oct 27.45, q 0.1775, w 255.69, Om 31.24, i 104.88; Om +0.70 -> J2000 approx
c77 = dict(name="C/1577 V1 (Marsden, approx J2000)", q=0.17748, e=0.99999, i=104.88, om=31.24 + 0.70, w=255.69, tp=0, M1=1.0)
obs77 = [O("1577-11-14", mansion="箕", sky="dusk", date_tol_days=2, label="cn 11-14 Wei/Ji dusk SW", **BJ),
         O("1577-11-30", mansion="牛", mag_limit=6, date_tol_days=8, date_step=2, label="cn later Dou/Niu", **BJ)]
r = scan(c77, obs77, "1577-09-01", "1578-01-30", step=0.5)
print("C/1577 V1 calibration:"); print(match.describe(r, top=2))
print(diagnose(c77, obs77, "1577-10-27.45"))
# E1502 vs C/1843 D1 trajectory at best T
r = [r for r in csv.DictReader(open("../predicted_returns.csv")) if r["name"].startswith("C/1843 D1")][0]
P = float(r["nbody_P_osc_y"]); q = float(r["nbody_q"])
c = dict(name="C/1843 D1", q=q, e=1 - q / P ** (2 / 3), i=float(r["nbody_i"]), om=float(r["nbody_om"]), w=float(r["nbody_w"]), tp=0, M1=float(r["M1"]))
for Ts in ["1502-12-23", "1502-12-25", "1502-12-27"]:
    T = astro.parse_date(Ts); print("C/1843 D1 T=", Ts)
    for d in ["1502-11-20", "1502-11-28", "1502-12-03", "1502-12-08", "1502-12-15", "1502-12-22", "1503-01-01", "1503-01-10", "1503-01-25"]:
        e = evaluate_obs(c, O(d, **BJ), np.array([T])); jd = astro.parse_date(d)
        m = mansions.mansion_of(float(e["ra_date"][0]), jd)
        print(f"   {d} RA {float(e['ra_date'][0]):6.1f} Dec {float(e['dec_date'][0]):+5.1f} {m[0]}+{m[1]:.1f} m {float(e['mag'][0]):5.1f} el {float(e['elong'][0]):4.0f} r {float(e['r'][0]):.2f} D {float(e['delta'][0]):.2f}")
