"""predict_historic.py -- copy of predict_returns.py adapted for
../elements_historic.csv (SBDB comets with per=null, see
build_elements_historic.py).  Differences: ALL previous returns back to
-1500 are listed (n = 1..N, up to 40; the first return before -1500 is also
listed and flagged), output ../predicted_returns_historic.csv, default 2
workers.  Original docstring follows.

Predict previous perihelion passages (back to -3000; flagged if before
-1000) for every comet in ../elements.csv and assess naked-eye visibility.

Two estimates per return n = 1..3:
  * Kepler:  T_n = tp - n*P (P = catalogue osculating heliocentric period),
             sigma_n = n*sigma_P; the 3-sigma window is widened by a
             perturbation allowance of 3% of P*sqrt(n) (planetary
             perturbations change the period of a long-period comet by up
             to several %).
  * N-body:  backward integration (nbody.py) of the nominal orbit and of
             clones with P*(1 +- sigma_P/P) and P*(1 +- 3 sigma_P/P); the
             1-sigma / 3-sigma windows are the envelopes of the clone T's,
             widened by +-0.5% of n*P for non-gravitational/model error.
             N-body is the preferred value (it includes the
             heliocentric->barycentric 'original orbit' effect, which for
             P > ~1000 yr can shift the previous T by centuries).

Naked-eye test: for T sampled across the N-body 1-sigma window, compute
the comet's brightest magnitude over the apparition (T-150 .. T+200 d,
only nights with solar elongation > 20 deg), m = M1 + 5 log D + 10 log r
(M1 default 6).  'm_best' = brightest over the sampled T (most favourable
geometry), 'm_worst' = the faintest peak (least favourable).  The comet's
real absolute magnitude at an ancient return is unknown (fading, outbursts),
so treat 'naked_eye' as a ranking aid.

Run: python predict_returns.py [--only NAME] [--workers N]
"""
import argparse
import csv
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import astro
import match
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data", "predicted_returns_historic.csv")
ELEM = os.path.join(HERE, "..", "data", "elements_historic.csv")
NMAX = 40
JD_M3000 = astro.jd_from_calendar(-2999, 3, 1)
JD_M1000 = astro.jd_from_calendar(-1500, 1, 1)   # cut-off -1500 (name kept from original)


def peak_mag(c, T, M1, el_min=20.0):
    """Brightest magnitude during an apparition with perihelion T."""
    days = np.arange(-150, 201, 2.0)
    best = (99.0, None, None, None)
    for d in days:
        jd = T + d
        g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], [T], jd, light_time=False)
        if g["elong"][0] < el_min:
            continue
        m = float(astro.comet_magnitude(M1, g["r"], g["delta"])[0])
        if m < best[0]:
            best = (m, d, float(g["delta"][0]), float(g["elong"][0]))
    return best


def process(row):
    t0 = time.time()
    c = dict(name=row["name"], q=float(row["q"]), e=float(row["e"]), i=float(row["i"]), om=float(row["om"]),
             w=float(row["w"]), tp=float(row["tp_jd"]), epoch=float(row["epoch"] or row["tp_jd"]))
    P = float(row["per_y"])
    sP = float(row["per_sigma_y"] or 0)
    M1 = float(row["M1"]) if row["M1"] not in ("", None) else 6.0
    m1src = row.get("M1_source", "")
    frac = sP / P
    facs = [1.0]
    for k in (1, 3):
        for sg in (-1, 1):
            f = 1 + sg * k * frac
            f = min(max(f, 0.3), 3.0)
            facs.append(f)
    facs = sorted(set(facs), key=lambda x: (x != 1.0, x))
    nmax = min(NMAX, int((c["tp"] - JD_M1000) / (P * 365.25 * (1 - 3 * frac if frac < 0.3 else 0.1))) + 2)
    # integrate (stop at -3000)
    try:
        runs = nbody.integrate_back(c, JD_M3000, period_factors=facs, max_passages=nmax)
    except Exception as ex:  # pragma: no cover
        runs = [[] for _ in facs]
    nominal = runs[0]
    out = []
    for n in range(1, nmax + 1):
        Tk = c["tp"] - n * P * 365.25
        if Tk < JD_M3000 - 0.5 * P * 365.25 and n > 1:
            break
        sk = n * sP * 365.25
        pert = 0.03 * P * math.sqrt(n) * 365.25
        rec = dict(name=c["name"], n_back=n, q=c["q"], e=c["e"], i=c["i"], per_y=P, per_sigma_y=sP,
                   M1=M1, M1_source=m1src,
                   T_kepler=astro.fmt_jd(Tk), T_kepler_jd=round(Tk, 1),
                   kep_1sig_lo=astro.fmt_jd(Tk - sk), kep_1sig_hi=astro.fmt_jd(Tk + sk),
                   kep_3sig_lo=astro.fmt_jd(Tk - 3 * sk - pert), kep_3sig_hi=astro.fmt_jd(Tk + 3 * sk + pert))
        nb = nominal[n - 1] if len(nominal) >= n else None
        if nb is None:
            rec.update(T_nbody="before -3000" if Tk < JD_M3000 + 3650 else "not found", T_nbody_jd="")
            Tc = Tk
            lo1, hi1 = Tk - sk, Tk + sk
            lo3, hi3 = Tk - 3 * sk - pert, Tk + 3 * sk + pert
            i_n, om_n, w_n, q_n = c["i"], c["om"], c["w"], c["q"]
        else:
            Tc = nb["T"]
            t1 = [Tc] + [r[n - 1]["T"] for f, r in zip(facs, runs) if len(r) >= n and abs(f - 1) <= frac * 1.01 + 1e-12]
            t3 = [Tc] + [r[n - 1]["T"] for f, r in zip(facs, runs) if len(r) >= n]
            ng = 0.005 * n * P * 365.25
            lo1, hi1 = min(t1), max(t1)
            lo3, hi3 = min(t3) - ng, max(t3) + ng
            # if a +-3 sigma clone did not reach n passages (e.g. pushed before -3000), widen with Kepler
            if any(len(r) < n for r in runs):
                lo3 = min(lo3, Tk - 3 * sk - pert)
            i_n, om_n, w_n, q_n = nb["i"], nb["om"], nb["w"], nb["q"]
            rec.update(T_nbody=astro.fmt_jd(Tc, True), T_nbody_jd=round(Tc, 2),
                       nbody_q=round(nb["q"], 4), nbody_i=round(nb["i"], 2), nbody_om=round(nb["om"], 2),
                       nbody_w=round(nb["w"], 2), nbody_P_osc_y=round(nb["P_osc_yr"], 1))
        rec.update(win_1sig_lo=astro.fmt_jd(lo1), win_1sig_hi=astro.fmt_jd(hi1),
                   win_3sig_lo=astro.fmt_jd(lo3), win_3sig_hi=astro.fmt_jd(hi3),
                   win_3sig_halfwidth_y=round((hi3 - lo3) / 2 / 365.25, 2),
                   before_minus1500=Tc < JD_M1000)
        # naked-eye assessment over the 1-sigma window
        cc = dict(q=q_n, e=c["e"], i=i_n, om=om_n, w=w_n)
        if Tc >= JD_M3000 + 400:
            Ts = np.unique(np.linspace(max(lo1, JD_M3000 + 200), hi1, 9)) if hi1 - lo1 > 1 else np.array([Tc])
            peaks = [peak_mag(cc, T, M1) for T in Ts]
            ms = [p[0] for p in peaks]
            kb = int(np.argmin(ms)); kw = int(np.argmax(ms))
            pn = peak_mag(cc, Tc, M1)
            m_best, m_worst = ms[kb], ms[kw]
            rec.update(m_peak_nominal=round(pn[0], 1), delta_at_peak_nominal=round(pn[2], 2) if pn[2] else "",
                       m_best=round(m_best, 1), T_best_geom=astro.fmt_jd(Ts[kb]), m_worst=round(m_worst, 1),
                       T_worst_geom=astro.fmt_jd(Ts[kw]))
            if m_worst < 3.0:
                ne = "very likely"
            elif m_worst < 4.0:
                ne = "likely"
            elif m_best < 4.0:
                ne = "possible (geometry-dependent)"
            elif m_best < 5.5:
                ne = "marginal"
            else:
                ne = "unlikely"
            rec["naked_eye"] = ne
        else:
            rec["naked_eye"] = "n/a (before DE406 range)"
        out.append(rec)
        if Tc < JD_M1000:
            break
    sys.stderr.write(f"{c['name']}: {len(out)} returns, {time.time() - t0:.1f}s\n")
    return out


COLS = ["name", "n_back", "q", "e", "i", "per_y", "per_sigma_y", "M1", "M1_source",
        "T_nbody", "T_nbody_jd", "win_1sig_lo", "win_1sig_hi", "win_3sig_lo", "win_3sig_hi",
        "win_3sig_halfwidth_y", "before_minus1500",
        "T_kepler", "T_kepler_jd", "kep_1sig_lo", "kep_1sig_hi", "kep_3sig_lo", "kep_3sig_hi",
        "nbody_q", "nbody_i", "nbody_om", "nbody_w", "nbody_P_osc_y",
        "m_peak_nominal", "delta_at_peak_nominal", "m_best", "T_best_geom", "m_worst", "T_worst_geom", "naked_eye"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    rows = match.load_elements(ELEM)
    if a.only:
        rows = [r for r in rows if a.only.lower() in r["name"].lower()]
    with ProcessPoolExecutor(a.workers) as ex:
        results = list(ex.map(process, rows))
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        wr.writeheader()
        for res in results:
            for rec in res:
                wr.writerow(rec)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
