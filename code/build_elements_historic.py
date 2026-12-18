"""Build ../elements_historic.csv: long-period comets (q < 2 AU) whose JPL SBDB
orbit is elliptical with semi-major axis a in the P = 200-10000 yr range
but which SBDB lists WITHOUT a period (per = null), so the original
SBDB per_y query used by build_elements.py missed them.

Input: raw/sbdb_query_pernull_historic.csv -- rows of the SBDB query API
  (sbdb_query.api, sb-kind=c, q<2, a in 30..520 AU; fields
  full_name,q,e,i,om,w,tp,a,per_y,epoch,data_arc,M1), fetched 2026-12-15
  (via WebFetch, stored copy), restricted to per_y = null.
Rounded query output: q (3 dp) and e (4 dp) lose precision for e ~ 0.999,
so e is recomputed as 1 - q/a with a (4 significant figures) and
P = a**1.5.  C/1811 F1 uses the SBDB single-object full-precision values
(SAO_2008, Herz).  C/1680 V1 uses q = 0.00622 AU (Marsden & Williams
catalogue value; SBDB rounded 0.006).
Period uncertainty: estimated from the data arc exactly as in
build_elements.py (fit to the 190 SBDB comets with sigma_per; x2 before 1900).
M1: rough literature absolute magnitudes (H10) for the great comets; NOT
re-verified against the sources this session (WebFetch budget exhausted)
-> M1_source = 'literature_approx_unverified'; others default 6.

Run: python build_elements_historic.py
"""
import csv
import os

import astro
from build_elements import est_sigma_frac

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "data", "raw", "sbdb_query_pernull_historic.csv")
OUT = os.path.join(HERE, "..", "data", "elements_historic.csv")
FIELDS = "full_name,q,e,i,om,w,tp,a,per_y,epoch,data_arc,M1".split(",")

FULLPREC = {  # SBDB single-object lookup, full precision
    "C/1811 F1 (Great comet)": dict(q=1.035412, e=0.995125, i=106.9342, om=143.0497, w=65.4097,
                                    tp=2382768.2562, epoch=2382760.5, a=212.3922051,
                                    src="JPL SBDB single-object lookup, full precision (SAO_2008, Herz; 2-body)"),
}
Q_LIT = {"C/1680 V1": (0.00622, "q from Marsden & Williams catalogue (SBDB query rounds to 0.006)")}
M1_LIT = {  # approximate H10 (Vsekhsvyatskii / Kronk-type values), +-1 mag, unverified
    "C/1811 F1 (Great comet)": 0.0,
    "C/1807 R1 (Great comet)": 1.6,
    "C/1825 N1 (Pons)": 1.8,
    "C/1680 V1": 4.0,
    "C/1769 P1 (Messier)": 4.0,
    "C/1844 Y1 (Great comet)": 4.0,
    "C/1847 C1 (Hind)": 5.5,
}
PMIN, PMAX = 200.0, 10500.0   # 10500: keep C/1847 C1 (Hind, P~10300 yr) as a borderline case


def main():
    out = []
    for r in csv.reader(open(RAW, encoding="utf-8")):
        r = dict(zip(FIELDS, r))
        name = r["full_name"]
        q, a = float(r["q"]), float(r["a"])
        i, om, w, tp, epoch = (float(r[k]) for k in ("i", "om", "w", "tp", "epoch"))
        src = "JPL SBDB query API (rounded; heliocentric osculating, J2000 ecliptic); e = 1 - q/a"
        notes = []
        if name in FULLPREC:
            fp = FULLPREC[name]
            q, a, i, om, w, tp, epoch = fp["q"], fp["a"], fp["i"], fp["om"], fp["w"], fp["tp"], fp["epoch"]
            src = fp["src"]
        if name in Q_LIT:
            q = Q_LIT[name][0]; notes.append(Q_LIT[name][1])
        e = 1 - q / a
        P = a ** 1.5
        if not (PMIN <= P <= PMAX):
            continue
        if P > 10000:
            notes.append("P slightly above 10000 yr (borderline, kept)")
        arc = float(r["data_arc"]) if r["data_arc"] not in ("", "null") else None
        yr = astro.calendar_from_jd(tp)[0]
        sP = est_sigma_frac(arc, P, yr) * P
        M1 = M1_LIT.get(name)
        m1src = "literature_approx_unverified" if M1 is not None else "default_6"
        if name.startswith("C/1965 S1-B"):
            notes.append("fragment B of Ikeya-Seki (A is in elements.csv)")
        out.append(dict(name=name, q=q, e=round(e, 7), i=i, om=om, w=w, tp_jd=tp, tp_date=astro.fmt_jd(tp, True),
                        per_y=round(P, 1), per_sigma_y=f"{sP:.4g}", per_sigma_pct=f"{100 * sP / P:.4g}",
                        per_sigma_source="estimated_from_arc", M1=M1 if M1 is not None else "", M1_source=m1src,
                        epoch=epoch, data_arc_d=arc if arc is not None else "", kind="long-period",
                        source=src, notes="; ".join(notes)))
    out.sort(key=lambda d: d["tp_jd"])
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        wr.writeheader()
        wr.writerows(out)
    print(f"wrote {len(out)} rows to {OUT}")


if __name__ == "__main__":
    main()
