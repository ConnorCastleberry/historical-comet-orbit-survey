"""Match a historical comet record against a known orbit by scanning the
perihelion time T.

Model ("fixed orientation" approximation)
-----------------------------------------
The comet moves on a two-body Keplerian orbit about the Sun whose shape
(q, e) and orientation (i, Omega, omega; ecliptic & equinox J2000) are held
FIXED in inertial space, only the perihelion time T is varied.  This is the
classical approach of Hasegawa, Kiang, Yeomans etc. for linking ancient
records: over a few revolutions planetary perturbations change T by months
to years but change the orientation by only a few tenths of a degree to a
few degrees (more after close Jupiter encounters), and q by a few percent.
Because the elements are referred to a fixed (J2000) frame, the comet's
geocentric J2000 RA/Dec is computed and then precessed to the mean equator
of date (Vondrak 2011 long-term precession) for comparison with
star-referenced positions (e.g. lunar mansions).  Earth comes from the DE406
long ephemeris (-3000..3000); nutation, aberration (< 0.01 deg) and
parallax are neglected; light-time is included.

Record conventions
------------------
* date: civil date, proleptic Julian calendar (Gregorian from 1582-10-15),
  astronomical year numbering, as 'YYYY-MM-DD' string or JD.  The date is
  taken as local evening/morning; we evaluate at 0h UT + delta_t, which is
  fine for comets (motion < 1-2 deg/day except at very close approach);
  use date_tol_days to widen.
* position: any of
    - ra, dec (+ radius) in the mean equator of date (frame='date') or J2000;
    - ra_range (lo, hi) [deg, of date] and/or dec_range;
    - mansion ('井', '東井', 'jing') and optional du (入宿度) -> RA range of date;
    - asterism ('五車', '紫宮', ...) -> circle of date.
* sky: 'dawn_east' (seen in the east at dawn) / 'dusk_west' / 'dawn' / 'dusk'
  / None.  Checked at nautical twilight (Sun at -12 deg) for latitude lat.

Brightness: m = M1 + 5 log10(Delta) + 2.5 n log10(r), n = 4 (K1 = 10);
M1 defaults to 6 if the catalogue has none.  The comet's absolute magnitude
at ancient returns is not known; the m<mag_limit test is a soft filter.

Usage example
-------------
    from match import Observation, scan, load_comet
    c = load_comet('1P/Halley')
    obs = Observation(date='837-04-10', mansion='女', sky=None)
    res = scan(c, [obs], T_lo='837-01-01', T_hi='837-06-01', step=0.5)
    for s in res['solutions']: print(s)
"""
from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

import astro
import mansions

HERE = os.path.dirname(os.path.abspath(__file__))
ELEMENTS_CSV = os.path.join(HERE, "..", "data", "elements.csv")


@dataclass
class Observation:
    date: object                      # 'YYYY-MM-DD' (Julian cal., astro year) or JD (UT)
    ra: Optional[float] = None        # deg
    dec: Optional[float] = None       # deg
    radius: Optional[float] = None    # deg, uncertainty radius for ra/dec
    frame: str = "date"               # 'date' or 'j2000' for ra/dec
    ra_range: Optional[tuple] = None  # (lo, hi) deg, mean equator of date
    dec_range: Optional[tuple] = None # (lo, hi) deg
    mansion: Optional[str] = None
    du: Optional[float] = None
    du_tol: float = 2.0               # du half-width around stated du
    ra_slop: float = 3.0              # extra deg added on each side of RA ranges
    asterism: Optional[str] = None
    asterism_slop: float = 3.0        # extra deg added to asterism radius
    sky: Optional[str] = None         # 'dawn_east','dusk_west','dawn','dusk'
    lat: float = 34.3                 # observer latitude (Chang'an/Luoyang ~34.3-34.7N)
    lon: float = 108.9                # observer east longitude (deg), Chang'an
    local_hour: Optional[float] = None  # local mean solar time of the sighting; default
                                      # 4.5 for dawn, 19.5 for dusk, 21 otherwise ("that night")
    date_tol_days: float = 0.0        # +- days (for month/season-precision dates)
    date_step: float = 1.0
    min_elong: float = 15.0
    mag_limit: float = 4.0
    label: str = ""

    def jd_ut(self) -> float:
        """JD (UT) of the sighting: civil date at local_hour local mean time."""
        if isinstance(self.date, (int, float)):
            return float(self.date)
        jd0 = astro.parse_date(self.date)          # 0h UT of the civil date
        h = self.local_hour
        if h is None:
            sk = (self.sky or "").lower()
            h = 4.5 if ("dawn" in sk or "morning" in sk) else (19.5 if ("dusk" in sk or "evening" in sk) else 21.0)
        return jd0 + (h - self.lon / 15.0) / 24.0


def load_elements(path=ELEMENTS_CSV):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def _f(x, default=None):
    try:
        if x is None or x == "" or str(x).lower() in ("null", "nan", "none"):
            return default
        return float(x)
    except ValueError:
        return default


def load_comet(name, path=ELEMENTS_CSV):
    """Look up a comet in elements.csv by (sub)string of its name."""
    rows = load_elements(path)
    hits = [r for r in rows if name.lower() == r["name"].lower()]
    if not hits:
        hits = [r for r in rows if name.lower() in r["name"].lower()]
    if not hits:
        raise KeyError(name)
    r = hits[0]
    return dict(name=r["name"], q=float(r["q"]), e=float(r["e"]), i=float(r["i"]),
                om=float(r["om"]), w=float(r["w"]), tp=float(r["tp_jd"]),
                per_y=_f(r.get("per_y")), M1=_f(r.get("M1"), 6.0),
                per_sigma_y=_f(r.get("per_sigma_y")), epoch=_f(r.get("epoch"), float(r["tp_jd"])))


def _to_jd(x):
    if x is None:
        return None
    if isinstance(x, (int, float, np.floating)):
        return float(x)
    return astro.parse_date(x)


def _in_ra_range(ra, lo, hi):
    """True if ra within [lo, hi] (deg, interval may wrap)."""
    w = (hi - lo) % 360.0
    if hi - lo >= 360:
        return np.ones_like(ra, dtype=bool)
    return ((ra - lo) % 360.0) <= w


def _ra_dist(ra, lo, hi):
    """Angular RA distance (deg) outside [lo, hi]; 0 inside."""
    w = (hi - lo) % 360.0
    d = (ra - lo) % 360.0
    out = np.where(d <= w, 0.0, np.minimum(d - w, 360.0 - d))
    return out


def evaluate_obs(comet, obs: Observation, T, jd_ut=None):
    """Evaluate one observation (at one date) for an array of perihelion times.

    Returns dict of arrays: ok, pos_ok, sep (deg; position mismatch metric),
    mag, elong, r, delta, ra_date, dec_date, sky_ok.
    """
    if jd_ut is None:
        jd_ut = obs.jd_ut()
    jd_tt = float(astro.ut_to_tt(jd_ut))
    T = np.asarray(T, dtype=float)
    g = astro.comet_geometry(comet["q"], comet["e"], comet["i"], comet["om"], comet["w"], T, jd_tt)
    ra, dec = g["ra_date"], g["dec_date"]
    sep = np.zeros_like(ra)
    pos_ok = np.ones_like(ra, dtype=bool)
    # --- explicit coordinates
    if obs.ra is not None and obs.dec is not None:
        if obs.frame.lower().startswith("j2000"):
            r0, d0 = astro.j2000_to_date(np.array([obs.ra]), np.array([obs.dec]), jd_tt)
            r0, d0 = float(r0[0]), float(d0[0])
        else:
            r0, d0 = obs.ra, obs.dec
        s = astro.ang_sep(ra, dec, r0, d0)
        rad = obs.radius if obs.radius is not None else 5.0
        pos_ok &= s <= rad
        sep = np.maximum(sep, s)
    elif obs.ra is not None:  # RA only (e.g. from a mansion conversion done by caller)
        rad = obs.radius if obs.radius is not None else 5.0
        d = np.abs(astro.wrap180(ra - obs.ra))
        pos_ok &= d <= rad
        sep = np.maximum(sep, d)
    # --- RA / Dec ranges
    if obs.ra_range is not None:
        lo, hi = obs.ra_range
        d = _ra_dist(ra, lo - obs.ra_slop, hi + obs.ra_slop)
        pos_ok &= d == 0
        sep = np.maximum(sep, _ra_dist(ra, lo, hi) * np.cos(np.radians(dec)))
    if obs.dec_range is not None:
        lo, hi = obs.dec_range
        d = np.where(dec < lo, lo - dec, np.where(dec > hi, dec - hi, 0.0))
        pos_ok &= d <= 2.0
        sep = np.maximum(sep, d)
    # --- mansion
    if obs.mansion:
        lo, hi = mansions.mansion_ra_range(obs.mansion, jd_tt, du=obs.du, du_tol=obs.du_tol)
        d = _ra_dist(ra, lo - obs.ra_slop, hi + obs.ra_slop)
        pos_ok &= d == 0
        # mismatch metric: RA distance outside the strict mansion interval, as great-circle-ish
        sep = np.maximum(sep, _ra_dist(ra, lo, hi) * np.cos(np.radians(dec)))
    # --- asterism
    if obs.asterism:
        a_ra, a_dec, a_rad = mansions.asterism_region(obs.asterism, jd_tt)
        s = astro.ang_sep(ra, dec, a_ra, a_dec)
        pos_ok &= s <= a_rad + obs.asterism_slop
        sep = np.maximum(sep, np.maximum(s - a_rad, 0.0))
    # --- brightness / elongation
    M1 = comet.get("M1")
    if M1 is None or (isinstance(M1, float) and np.isnan(M1)):
        M1 = 6.0   # missing only; M1 = 0 is a valid absolute magnitude
    mag = astro.comet_magnitude(M1, g["r"], g["delta"], comet.get("n", 4.0))
    elong_ok = g["elong"] >= obs.min_elong
    mag_ok = mag <= obs.mag_limit
    # --- sky / twilight
    sky_ok = np.ones_like(ra, dtype=bool)
    if obs.sky:
        sk = obs.sky.lower()
        morning = "dawn" in sk or "morning" in sk
        alt, az = astro.twilight_altaz(ra, dec, g["sun_ra_date"], g["sun_dec_date"], obs.lat,
                                       sun_alt=-12.0, morning=morning)
        sky_ok &= alt >= 2.0
        if "east" in sk:
            sky_ok &= (az > 0) & (az < 180)
        if "west" in sk:
            sky_ok &= (az > 180) & (az < 360)
    ok = pos_ok & elong_ok & mag_ok & sky_ok
    return dict(ok=ok, pos_ok=pos_ok, sep=sep, mag=mag, elong=g["elong"], r=g["r"],
                delta=g["delta"], ra_date=ra, dec_date=dec, sky_ok=sky_ok, mag_ok=mag_ok,
                elong_ok=elong_ok)


def evaluate_obs_with_date_tol(comet, obs: Observation, T):
    """As evaluate_obs but allows the date to float within +-date_tol_days;
    for each T the best-matching date is kept."""
    jd0 = obs.jd_ut()
    if obs.date_tol_days <= 0:
        out = evaluate_obs(comet, obs, T, jd0)
        out["jd_used"] = np.full(len(np.atleast_1d(T)), jd0)
        return out
    best = None
    for dj in np.arange(-obs.date_tol_days, obs.date_tol_days + 1e-9, obs.date_step):
        r = evaluate_obs(comet, obs, T, jd0 + dj)
        r["jd_used"] = np.full(len(r["ok"]), jd0 + dj)
        # score: ok first, then smallest sep, then brightest
        score = (~r["ok"]) * 1e6 + r["sep"] * 100 + r["mag"]
        if best is None:
            best = r; best_score = score
        else:
            upd = score < best_score
            for k in best:
                best[k] = np.where(upd, r[k], best[k])
            best_score = np.where(upd, score, best_score)
    return best


def _intervals(T, mask):
    """Contiguous runs of True in mask -> list of (i0, i1) inclusive."""
    runs = []
    idx = np.flatnonzero(mask)
    if len(idx) == 0:
        return runs
    splits = np.flatnonzero(np.diff(idx) > 1)
    starts = np.r_[idx[0], idx[splits + 1]]
    ends = np.r_[idx[splits], idx[-1]]
    return list(zip(starts, ends))


def scan(comet, observations: Sequence[Observation], T_lo=None, T_hi=None, step=0.5,
         T_grid=None, require_all=True, max_solutions=20, min_ok=None):
    """Scan perihelion time T over [T_lo, T_hi] (JD or 'YYYY-MM-DD').

    All observations must be satisfied (require_all=True), or at least one
    (require_all=False), or at least min_ok of them (robust mode for long
    logs that contain scribal errors; failing observations are reported).
    Returns dict with 'T' grid, per-observation results, the combined mask
    and a list of 'solutions' = contiguous T intervals with the best T
    (minimum total mismatch) in each.
    """
    if T_grid is None:
        lo, hi = _to_jd(T_lo), _to_jd(T_hi)
        T = np.arange(lo, hi + step / 2, step)
    else:
        T = np.asarray(T_grid, dtype=float)
    per = [evaluate_obs_with_date_tol(comet, o, T) for o in observations]
    oks = np.array([p["ok"] for p in per])
    nok = oks.sum(axis=0)
    if min_ok is None:
        min_ok = len(observations) if require_all else 1
    comb = nok >= min_ok
    # robust mismatch: separations of satisfied observations + capped (10 deg) for failed ones
    seps = np.array([p["sep"] for p in per])
    total_sep = np.sum(np.where(oks, seps, np.minimum(seps, 10.0) + 2.0), axis=0)
    sols = []
    for i0, i1 in _intervals(T, comb):
        seg = slice(i0, i1 + 1)
        k = i0 + int(np.argmin(total_sep[seg] + 0.01 * np.abs(np.arange(i1 - i0 + 1) - (i1 - i0) / 2)))
        sol = dict(T_start=T[i0], T_end=T[i1], T_best=T[k],
                   T_start_str=astro.fmt_jd(T[i0], True), T_end_str=astro.fmt_jd(T[i1], True),
                   T_best_str=astro.fmt_jd(T[k], True), total_sep=float(total_sep[k]),
                   n_ok=int(nok[k]), failed=[o.label or str(o.date) for o, p in zip(observations, per) if not p["ok"][k]],
                   obs=[dict(label=o.label or str(o.date), ra_date=float(p["ra_date"][k]),
                             dec_date=float(p["dec_date"][k]), mag=float(p["mag"][k]),
                             elong=float(p["elong"][k]), r=float(p["r"][k]),
                             delta=float(p["delta"][k]), sep=float(p["sep"][k]),
                             mansion=mansions.mansion_of(float(p["ra_date"][k]),
                                                         float(p["jd_used"][k])))
                        for o, p in zip(observations, per)])
        sols.append(sol)
    sols.sort(key=lambda s: s["total_sep"])
    # also report the overall best T even if no full solution (diagnostics)
    pos_all = np.array([p["pos_ok"] for p in per]).all(axis=0)
    kbest = int(np.argmin(total_sep))
    return dict(T=T, per_obs=per, mask=comb, solutions=sols[:max_solutions],
                n_solutions=len(sols), best_any_T=T[kbest], best_any_sep=float(total_sep[kbest]),
                frac_T_ok=float(comb.mean()), frac_pos_ok=float(pos_all.mean()))


def predicted_window(comet, n_back=1, sigma_mult=3.0, perturb_frac=0.02):
    """Window for the n-th previous perihelion from n*P with +-sigma_mult sigma,
    widened by a perturbation term perturb_frac*P*sqrt(n)."""
    P = comet["per_y"] * 365.25
    sP = (comet.get("per_sigma_y") or 0.0) * 365.25
    Tc = comet["tp"] - n_back * P
    half = sigma_mult * n_back * sP + perturb_frac * P * math.sqrt(n_back)
    return Tc - half, Tc + half, Tc


def describe(res, top=5):
    lines = [f"T grid: {astro.fmt_jd(res['T'][0])} .. {astro.fmt_jd(res['T'][-1])} "
             f"({len(res['T'])} pts); fraction of T satisfying all: {res['frac_T_ok']:.4f}; "
             f"solutions: {res['n_solutions']}"]
    for s in res["solutions"][:top]:
        lines.append(f"  T in [{s['T_start_str']} .. {s['T_end_str']}], best {s['T_best_str']} "
                     f"(JD {s['T_best']:.1f}), mismatch {s['total_sep']:.2f} deg, "
                     f"{s['n_ok']}/{len(s['obs'])} obs satisfied" +
                     (f"; failed: {', '.join(s['failed'])}" if s['failed'] else ""))
        for o in s["obs"]:
            m = o["mansion"]
            lines.append(f"     {o['label']}: RA {o['ra_date']:.1f} Dec {o['dec_date']:+.1f} (of date; "
                         f"{m[0]}+{m[1]:.1f}du)  m={o['mag']:.1f} elong={o['elong']:.0f} "
                         f"r={o['r']:.2f} D={o['delta']:.2f} sep={o['sep']:.1f}")
    if not res["solutions"]:
        lines.append(f"  no T satisfies all constraints; least-mismatch T = "
                     f"{astro.fmt_jd(res['best_any_T'], True)} (sum sep {res['best_any_sep']:.1f} deg)")
    return "\n".join(lines)


def _cli():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--comet", required=True, help="name substring in elements.csv")
    ap.add_argument("--date", required=True, help="YYYY-MM-DD, Julian calendar, astronomical year")
    ap.add_argument("--mansion"); ap.add_argument("--du", type=float)
    ap.add_argument("--asterism")
    ap.add_argument("--ra", type=float); ap.add_argument("--dec", type=float)
    ap.add_argument("--radius", type=float, default=5.0)
    ap.add_argument("--frame", default="date")
    ap.add_argument("--sky")
    ap.add_argument("--date-tol", type=float, default=0.0)
    ap.add_argument("--T-lo"); ap.add_argument("--T-hi")
    ap.add_argument("--n-back", type=int, default=1)
    ap.add_argument("--step", type=float, default=0.5)
    ap.add_argument("--mag-limit", type=float, default=4.0)
    a = ap.parse_args()
    c = load_comet(a.comet)
    if a.T_lo and a.T_hi:
        lo, hi = a.T_lo, a.T_hi
    else:
        lo, hi, _ = predicted_window(c, a.n_back)
    o = Observation(date=a.date, mansion=a.mansion, du=a.du, asterism=a.asterism, ra=a.ra,
                    dec=a.dec, radius=a.radius, frame=a.frame, sky=a.sky,
                    date_tol_days=a.date_tol, mag_limit=a.mag_limit)
    print(c["name"])
    print(describe(scan(c, [o], lo, hi, a.step)))


if __name__ == "__main__":
    _cli()


def diagnose(comet, observations, T):
    """Per-observation comparison at a single perihelion time T: predicted
    RA/Dec of date, mansion+du, elongation, magnitude and pass/fail flags."""
    rows = []
    for o in observations:
        r = evaluate_obs(comet, o, np.array([float(_to_jd(T))]))
        jd = o.jd_ut()
        m = mansions.mansion_of(float(r["ra_date"][0]), jd)
        rows.append(f"{o.label or o.date}: pred RA {r['ra_date'][0]:6.1f} Dec {r['dec_date'][0]:+5.1f} "
                    f"[{m[0]}+{m[1]:.1f}du] el {r['elong'][0]:5.1f} m {r['mag'][0]:5.1f} "
                    f"Δ {r['delta'][0]:.3f} | pos_ok {bool(r['pos_ok'][0])} sky_ok {bool(r['sky_ok'][0])} "
                    f"mag_ok {bool(r['mag_ok'][0])} sep {r['sep'][0]:.1f}")
    return "\n".join(rows)


def comet_for_return(comet, T_approx, max_passages=60):
    """Return a copy of `comet` whose (q, e, i, Omega, omega) are the N-body
    osculating elements at the perihelion passage nearest T_approx (JD or
    'YYYY-MM-DD').  Using these instead of the modern elements removes most
    of the orientation error of the fixed-orientation model for comets that
    have made many revolutions (e.g. 55P: Omega changed by ~10 deg since
    1366).  Also sets comet['T_nbody'] (no non-gravitational forces)."""
    import nbody
    Tj = _to_jd(T_approx)
    el = dict(q=comet["q"], e=comet["e"], i=comet["i"], om=comet["om"], w=comet["w"], tp=comet["tp"],
              epoch=comet.get("epoch") or comet["tp"])
    P = (comet["q"] / (1 - comet["e"])) ** 1.5 * 365.25 if comet["e"] < 1 else 1e6
    res = nbody.integrate_back(el, Tj - 0.6 * P, max_passages=max_passages)[0]
    if not res:
        return dict(comet)
    p = min(res, key=lambda x: abs(x["T"] - Tj))
    c = dict(comet)
    c.update(q=p["q"], e=p["e"], i=p["i"], om=p["om"], w=p["w"], T_nbody=p["T"])
    return c
