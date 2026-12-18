"""Build ../elements.csv from the SBDB query rows (raw/sbdb_rows.csv) plus
literature elements for the short/intermediate-period comets.

Period uncertainty:
* sigma_per from SBDB (days) when available  -> per_sigma_source = 'sbdb'
* otherwise estimated from an empirical fit to the 190 SBDB comets that do
  have sigma_per:  log10(sigma_P/P) = 0.582 - 1.959 log10(arc_d)
  + 0.597 log10(P_yr) - 0.538*[perihelion after 1990]   (scatter 0.42 dex)
  We use the pre-1990 branch and multiply by 2 for comets before 1900
  (visual/micrometer astrometry) -> per_sigma_source = 'estimated_from_arc'.
These are formal (statistical) uncertainties of the osculating period at
the catalogue epoch.  They do NOT include planetary perturbations or
non-gravitational forces, which dominate for well-observed comets; see
predicted_returns.csv for windows that include those.

Run:  python build_elements.py
"""
import csv
import math
import os

import astro

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "data", "raw", "sbdb_rows.csv")
FULL = os.path.join(HERE, "..", "data", "raw", "sbdb_fullprec.csv")   # full-precision q, e, tp, epoch
OUT = os.path.join(HERE, "..", "data", "elements.csv")

# SBDB single-object (full precision) elements, ecliptic & equinox J2000.
# tp in TT; epoch = osculation epoch.  M1 approximate (n=4 photometry).
LIT = [
    # name, q, e, i, om, w, tp_date(y,m,d), per_y, per_sigma_y, M1, epoch, arc_d, source, notes
    ("1P/Halley", 0.5748638313743413, 0.9679359956953211, 162.1905300439129, 59.09894720612437,
     112.2414314637764, None, 75.92, None, 5.5,
     2439875.5, 57852, "JPL SBDB single-object lookup, full precision (epoch 1968-02-21; NG A1=4.89e-10, A2=1.55e-10 au/d2)",
     "osculating at 1968 (tp is the osculating value, true 1986 T = Feb 9.46); returns known from -239 (Yeomans & Kiang 1981)"),
    ("109P/Swift-Tuttle", 0.959516155068868, 0.963225755046038, 113.453816997171, 139.3811920815948,
     152.9821676305871, None, 133.28, None, 4.0,
     2450000.5, 94131, "JPL SBDB single-object lookup, full precision (epoch 1995-10-10, no NG params)",
     "identified with comets of -68 (69 BC) and 188 AD (Yau, Yeomans & Weissman 1994)"),
    ("55P/Tempel-Tuttle", 0.976427915467506, 0.905552720972412, 162.486575379434, 235.270989149082,
     172.5002736828059, None, 33.24, None, 9.0,
     2451040.5, 48407, "JPL SBDB single-object lookup, full precision (epoch 1998-08-18; NG A1=1.58e-9, A2=9.2e-11 au/d2)",
     "1366 return (Chinese records) with Earth approach 0.023 AU; Leonid parent"),
    ("12P/Pons-Brooks", 0.7808611337784586, 0.954561244241766, 74.19091025149504, 255.8553515784109,
     198.9879991135792, None, 71.24, None, 5.0,
     2460211.5, 26285, "JPL SBDB single-object lookup, full precision (epoch 2023-09-25, no NG params)",
     "identified with 1385 and 1457 comets (Meyer, Kobayashi, Nakano & Green 2020)"),
    ("C/1858 L1 (Donati)", 0.578469, 0.996295, 116.9512, 167.3044, 129.1144, None, None, None, 3.3,
     2399960.5, 270, "SBDB single-object lookup (full precision, per null -> P from a=156.13 AU)",
     "tp JD 2399952.9645; period from a"),
]
LIT_TP_JD = {"C/1858 L1 (Donati)": 2399952.9645, "109P/Swift-Tuttle": 2448968.499784556, "55P/Tempel-Tuttle": 2450872.597734112, "12P/Pons-Brooks": 2460421.631157981, "1P/Halley": 2446469.973616147}

# approximate absolute magnitudes for some historic great comets lacking M1 in SBDB
M1_LIT = {
    "C/1861 J1 (Great comet)": 4.0,
    "C/1874 Q1 (Coggia)": 4.6,
    "C/1881 K1 (Great comet)": 4.0,
    "C/1882 R1-A (Great September comet)": 1.0,
    "C/1882 R1-B (Great September comet)": 1.0,
    "C/1882 R1-C (Great September comet)": 1.0,
    "C/1882 R1-D (Great September comet)": 1.0,
    "C/1843 D1 (Great March comet)": 4.0,
    "C/1965 S1-A (Ikeya-Seki)": 6.0,
}


def est_sigma_frac(arc_d, P, year):
    if arc_d is None or arc_d <= 0:
        arc_d = 30.0
    lg = 0.582 - 1.959 * math.log10(arc_d) + 0.597 * math.log10(P)
    if year >= 1990:
        lg -= 0.538
    f = 10 ** lg
    if year < 1900:
        f *= 2
    return min(f, 3.0)


def f(x):
    if x in (None, "", "null"):
        return None
    return float(x)


def main():
    out = []
    full = {r["full_name"]: r for r in csv.DictReader(open(FULL, encoding="utf-8"))}
    for r in csv.DictReader(open(RAW, encoding="utf-8")):
        fr = full.get(r["full_name"])
        if fr:   # full-precision values (the rounded query output loses up to ~50% of 1-e for e~0.9999)
            r = dict(r); r["q"], r["e"], r["tp"], r["epoch"] = fr["q"], fr["e"], fr["tp"], fr["epoch"]
        q, e = float(r["q"]), float(r["e"])
        P = f(r["per_y"])
        tp = float(r["tp"])
        yr = astro.calendar_from_jd(tp)[0]
        arc = f(r["data_arc"])
        sp = f(r["sigma_per"])
        if sp is not None:
            sP = sp / 365.25; src = "sbdb"
        else:
            sP = est_sigma_frac(arc, P, yr) * P; src = "estimated_from_arc"
        M1 = f(r["M1"]); m1src = "sbdb"
        if M1 is None and r["full_name"] in M1_LIT:
            M1 = M1_LIT[r["full_name"]]; m1src = "literature_approx"
        if M1 is None:
            m1src = "default_6"
        out.append(dict(name=r["full_name"], q=q, e=e, i=float(r["i"]), om=float(r["om"]), w=float(r["w"]),
                        tp_jd=tp, tp_date=astro.fmt_jd(tp, True), per_y=P, per_sigma_y=sP,
                        per_sigma_pct=100 * sP / P, per_sigma_source=src, M1=M1 if M1 is not None else "",
                        M1_source=m1src, epoch=f(r["epoch"]), data_arc_d=arc if arc is not None else "",
                        kind="long-period", source="JPL SBDB query (heliocentric osculating, J2000 ecliptic)",
                        notes=""))
    for (name, q, e, i, om, w, tpd, P, sP, M1, epoch, arc, source, notes) in LIT:
        tp = LIT_TP_JD.get(name) or astro.jd_from_calendar(*tpd)
        if P is None:
            a = q / (1 - e); P = a ** 1.5
        yr = astro.calendar_from_jd(tp)[0]
        if sP is None:
            if name.startswith("C/"):
                sP = est_sigma_frac(arc, P, yr) * P; src = "estimated_from_arc"
            else:
                sP = 0.0; src = "negligible_formal (perturbations/NG dominate)"
        else:
            src = "literature"
        out.append(dict(name=name, q=q, e=e, i=i, om=om, w=w, tp_jd=round(tp, 4), tp_date=astro.fmt_jd(tp, True),
                        per_y=round(P, 2), per_sigma_y=sP, per_sigma_pct=100 * sP / P, per_sigma_source=src,
                        M1=M1, M1_source="literature_approx", epoch=epoch, data_arc_d=arc or "",
                        kind="periodic" if not name.startswith("C/") else "long-period", source=source,
                        notes=notes))
    out.sort(key=lambda d: d["tp_jd"])
    cols = list(out[0].keys())
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols)
        wr.writeheader()
        for d in out:
            d = dict(d)
            for k in ("per_sigma_y", "per_sigma_pct"):
                d[k] = f"{d[k]:.4g}"
            wr.writerow(d)
    print(f"wrote {len(out)} rows to {OUT}")


if __name__ == "__main__":
    main()
