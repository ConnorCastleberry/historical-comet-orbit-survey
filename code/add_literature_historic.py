"""Append literature-orbit comets (not in JPL SBDB with an elliptical period)
to ../elements_historic.csv.  Run AFTER build_elements_historic.py (which
rewrites the file).  Idempotent: rows already present are replaced.

Rows added (resumed run, 2026-12-15):
 * C/1743 X1 (Great comet, de Cheseaux): angles/q/T from the SBDB parabolic
   solution as shown in the Wikipedia infobox (q 0.222, i 47.142,
   Om 49.297, w 151.486, J2000 assumed; T 1744 Mar 1.85 per Marsden-type
   catalogue, infobox gives 1 March 1744); e = 0.995580, P = 354 yr from the
   unrestricted fit of Meyer & Kronk (2025, JAHH 28(1) 29-49), who get
   ~480 yr without the daylight observations -> sigma_P set to 63 yr
   (so +-3 sigma clones span ~165..543 yr).  M1 = 0.5 (Wikipedia infobox).
   q is recomputed consistently: a = P^(2/3), q kept 0.222 -> e = 1-q/a.
 * C/1874 H1 (Coggia): q 0.676 (0.675782), e 0.99882, i 66.3439,
   Om 120.49, w 152.38, T 1874 Jul 9.0 (+-0.5 d; ro.wikipedia list gives
   Jul 7 - unresolved), epoch JD 2405720.5 (Wikipedia infobox, from JPL
   SBDB/Horizons).  Heliocentric P = 13710 yr (outside 200-10000) but the
   barycentric inbound P is ~5510 yr (Wikipedia, Horizons) -> kept as a
   borderline case; previous return ~ -3640 (before DE406 range).  M1 5.7.
Excluded (logged only): C/1910 A1 (Great January comet): SBDB heliocentric
   P = 14202 yr (theskylive copy of SBDB: q 0.12895848, e 0.99978010,
   i 138.778, Om 90.029, w 320.892, Tp JD 2418689.0874), barycentric
   inbound aphelion ~1150 AU (P ~ 13800 yr); previous return ~ -11900 ->
   outside the project range.
C/2020 F3 (NEOWISE) is already in elements.csv (P ~ 4400 yr osculating).
"""
import csv
import os

import astro
from build_elements import est_sigma_frac

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data", "elements_historic.csv")

LIT = [
    dict(name="C/1743 X1 (Great comet, de Cheseaux)", q=0.222, P=354.0, sP=63.0, i=47.142, om=49.297, w=151.486,
         T=(1744, 3, 1.85), epoch=None, arc=71.0, M1=0.5, M1_source="literature (Wikipedia infobox M1)",
         per_sigma_source="literature spread (Meyer & Kronk 2025: 354 yr all obs, ~480 yr no daylight obs)",
         source="Angles/q: JPL SBDB parabolic solution via Wikipedia infobox; e,P: Meyer & Kronk 2025 JAHH 28(1):29-49",
         notes="Meyer & Kronk propose earlier apparitions 1402 (T 25 Mar), 1032, 676 (T 4 Nov), 336, -43 (weak)"),
    dict(name="C/1874 H1 (Coggia)", q=0.675782, e=0.99882, i=66.3439, om=120.49, w=152.38,
         T=(1874, 7, 9.0), epoch=2405720.5, arc=180.0, M1=5.7, M1_source="literature (Wikipedia infobox M1)",
         per_sigma_source="estimated_from_arc (arc assumed ~180 d)",
         source="Wikipedia infobox (JPL SBDB/Horizons), q/e/i from ro.wikipedia near-parabolic list",
         notes="heliocentric P 13710 yr; barycentric inbound P ~5510 yr -> previous T ~ -3640 (before DE406); T date +-2 d"),
]


def main():
    rows = list(csv.DictReader(open(OUT, encoding="utf-8")))
    cols = list(rows[0].keys())
    names = {d["name"] for d in LIT}
    rows = [r for r in rows if r["name"] not in names]
    for d in LIT:
        y, m, dd = d["T"]
        tp = astro.jd_from_calendar(y, m, int(dd)) + (dd - int(dd))
        if "P" in d:
            a = d["P"] ** (2 / 3); e = 1 - d["q"] / a; P = d["P"]; sP = d["sP"]
        else:
            e = d["e"]; a = d["q"] / (1 - e); P = a ** 1.5
            sP = est_sigma_frac(d["arc"], P, y) * P
        rows.append(dict(name=d["name"], q=d["q"], e=round(e, 7), i=d["i"], om=d["om"], w=d["w"], tp_jd=round(tp, 4),
                         tp_date=astro.fmt_jd(tp, True), per_y=round(P, 1), per_sigma_y=f"{sP:.4g}",
                         per_sigma_pct=f"{100 * sP / P:.4g}", per_sigma_source=d["per_sigma_source"], M1=d["M1"],
                         M1_source=d["M1_source"], epoch=d["epoch"] or round(tp, 4), data_arc_d=d["arc"],
                         kind="long-period (literature orbit)", source=d["source"], notes=d["notes"]))
    rows.sort(key=lambda r: float(r["tp_jd"]))
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols)
        wr.writeheader(); wr.writerows(rows)
    print(f"{len(rows)} rows in {OUT}")


if __name__ == "__main__":
    main()
