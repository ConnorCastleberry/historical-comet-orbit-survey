"""Uniform observation sets and a vectorised re-implementation of the match.scan
test, used by the false-alarm (placebo) calibration, the tolerance-sensitivity
test, the pre-1500 altitude check and the orientation test.

The per-era scan drivers encoded the observations of each event by hand.  For a
calibration the real and the randomised events must be encoded identically, so
here every event's observations are rebuilt mechanically from the catalogue:

* one observation per (date, position) of the event's records, where the date
  is the corrected date if any, else the recorded date, and only day-precision
  (date tolerance 0) and month-precision (+-14 d) dates are used;
* the position is the FIRST mansion or asterism named in the record's
  "Mansion/asterism" column that mansions.py recognises (later names in the
  same record usually describe the later track and carry no date);
* "dawn" or "dusk" in the time-of-day column sets the twilight test;
* the observing site is the capital of the culture and period.

The test applied to each observation is that of match.evaluate_obs with the
same defaults: mansion = RA interval of date between determinative stars +- 3
deg; asterism = within the asterism radius + 3 deg; elongation >= 15 deg;
m = M1 + 5 log Delta + 10 log r < 4; dawn/dusk records: altitude >= 2 deg at
nautical twilight.  Scan step 2 d over the N-body 3-sigma window intersected
with the event dates +- 365 d; min_ok = all observations if <= 2, else
max(2, ceil(0.6 n)); window fraction = days satisfying min_ok / full window.
"""
from __future__ import annotations

import csv
import math
import os
import re

import numpy as np

import astro
import mansions

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

SLOP = 3.0          # deg, as Observation.ra_slop and asterism_slop
MONTH_TOL, MONTH_STEP = 14.0, 4.0


# ------------------------------------------------------------------ sites
def site(culture: str, year: float):
    c = (culture or "").lower()
    if "korea" in c:
        if year < 936:
            return 35.8, 129.2          # Gyeongju
        if year < 1392:
            return 38.0, 126.6          # Kaesong
        return 37.6, 127.0              # Seoul
    if "japan" in c:
        return 35.0, 135.8
    if "vietnam" in c:
        return 21.0, 105.8
    if "chinese" in c or "china" in c:
        if year < 960:
            return 34.3, 108.9          # Chang'an / Luoyang
        if year < 1127:
            return 34.8, 114.3          # Kaifeng
        if year < 1279:
            return 30.3, 120.2          # Hangzhou
        return 39.9, 116.4              # Beijing
    if any(k in c for k in ("arab", "persian", "syriac", "babylon", "islamic", "armenian", "mughal")):
        return 33.3, 44.4
    if "nahua" in c or "maya" in c or "meso" in c:
        return 19.4, -99.1
    return 45.0, 10.0                   # Europe (Latin, Greek, Slavic)


# ------------------------------------------------------------------ positions
_SPLIT = re.compile(r"[;,/、，；\s→>\-~()（）]+")


def canon_position(text):
    """First recognised mansion/asterism in a 'Mansion/asterism' cell -> (kind, name)."""
    if not isinstance(text, str) or not text.strip():
        return None
    head = text.split("|")[0]
    for tok in _SPLIT.split(head):
        tok = tok.strip()
        if not tok:
            continue
        for cand in (tok, re.sub(r"(西垣|東垣|东垣|垣|宿|宮)$", "", tok), tok[:2] if len(tok) > 2 else None):
            if cand:
                c = mansions._canon(cand)
                if c is not None:
                    return c
    return None


def all_positions_pool(records):
    """Empirical pool of positions named in the catalogue (one entry per record with a position)."""
    return [r["pos"] for r in records if r["pos"] is not None]


# ------------------------------------------------------------------ records and events
def load_records(path=os.path.join(DATA, "comet_records_master.csv")):
    out = []
    with open(path, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            d = (r.get("Corrected date") or "").strip() or r["Date (Julian/Gregorian, astronomical year)"].strip()
            prec = (r.get("Date precision") or "").strip()
            parts = d.lstrip("-").split("-")
            if len(parts) == 3 and prec in ("day", ""):
                tol = 0.0
            elif len(parts) >= 2 and prec in ("day", "month"):
                d = d if len(parts) == 3 else d + "-15"
                tol = MONTH_TOL
            else:
                tol = None
            sky = (r.get("Time of day / sky") or "").strip().lower()
            sky = sky if sky in ("dawn", "dusk") else None
            try:
                year = float(r["Year (number)"])
            except ValueError:
                year = None
            lat, lon = site(r["Culture"], year if year is not None else 1000)
            out.append(dict(mid=r["Master ID"], event=r["Event ID"], date=d, tol=tol, sky=sky,
                            tod=(r.get("Time of day / sky") or "").strip().lower(),
                            pos=canon_position(r.get("Mansion/asterism")), culture=r["Culture"],
                            year=year, lat=lat, lon=lon, strict=r.get("Strict classification", ""),
                            basis=r.get("Strict basis", "")))
    return out


def event_observations(records, max_obs=10):
    """{event_id: [obs dict]} with one observation per distinct (date, position)."""
    ev = {}
    for r in records:
        if r["pos"] is None or r["tol"] is None or not r["event"]:
            continue
        try:
            jd0 = astro.parse_date(r["date"])
        except Exception:
            continue
        h = 4.5 if r["sky"] == "dawn" else (19.5 if r["sky"] == "dusk" else 21.0)
        jd = jd0 + (h - r["lon"] / 15.0) / 24.0
        key = (round(jd0), r["pos"])
        lst = ev.setdefault(r["event"], {})
        if key not in lst:
            lst[key] = dict(jd=jd, tol=r["tol"], sky=r["sky"], pos=r["pos"], lat=r["lat"], lon=r["lon"], mid=r["mid"])
    out = {}
    for e, d in ev.items():
        obs = sorted(d.values(), key=lambda o: o["jd"])
        if len(obs) > max_obs:     # keep an evenly spaced subset
            idx = np.unique(np.round(np.linspace(0, len(obs) - 1, max_obs)).astype(int))
            obs = [obs[i] for i in idx]
        out[e] = obs
    return out


# ------------------------------------------------------------------ candidate orbits
PERIODIC_PREFIX = ("1P/", "12P", "55P", "109")


def load_candidates(path=os.path.join(DATA, "predicted_returns.csv")):
    cands = []
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if not r["win_3sig_lo"] or "before" in r["T_nbody"] or not r["nbody_P_osc_y"]:
                continue
            if r["name"].startswith(PERIODIC_PREFIX):
                continue
            P = float(r["nbody_P_osc_y"]); q = float(r["nbody_q"])
            e = 1 - q / P ** (2 / 3)
            c = dict(name=r["name"], q=q, e=e, i=float(r["nbody_i"]), om=float(r["nbody_om"]),
                     w=float(r["nbody_w"]), M1=float(r["M1"] or 6))
            cands.append(dict(c=c, n=int(r["n_back"]), lo=astro.parse_date(r["win_3sig_lo"].lstrip("+")),
                              hi=astro.parse_date(r["win_3sig_hi"].lstrip("+")), Tn=float(r["T_nbody_jd"])))
    return cands


def select_candidates(cands, jd_first, jd_last):
    e_lo, e_hi = jd_first - 365, jd_last + 365
    emid = 0.5 * (jd_first + jd_last)
    chosen = {}
    for cd in cands:
        if max(cd["lo"], e_lo) >= min(cd["hi"], e_hi):
            continue
        k = cd["c"]["name"]
        if k not in chosen or abs(cd["Tn"] - emid) < abs(chosen[k]["Tn"] - emid):
            chosen[k] = cd
    return list(chosen.values())


# ------------------------------------------------------------------ geometry and tests
def precompute(comet, obs, T):
    """Geometry arrays for each observation and date offset: list over obs of dict with
    arrays (n_off, nT): ra, dec, elong, mag0 (magnitude for comet M1), skyalt."""
    out = []
    for o in obs:
        offs = np.arange(-o["tol"], o["tol"] + 1e-9, MONTH_STEP) if o["tol"] > 0 else np.array([0.0])
        ra, dec, el, mg, sk, jds = [], [], [], [], [], []
        for dj in offs:
            jd_tt = float(astro.ut_to_tt(o["jd"] + dj))
            g = astro.comet_geometry(comet["q"], comet["e"], comet["i"], comet["om"], comet["w"], T, jd_tt)
            ra.append(g["ra_date"]); dec.append(g["dec_date"]); el.append(g["elong"])
            mg.append(astro.comet_magnitude(comet["M1"], g["r"], g["delta"]))
            if o["sky"]:
                alt, _ = astro.twilight_altaz(g["ra_date"], g["dec_date"], g["sun_ra_date"], g["sun_dec_date"],
                                              o["lat"], sun_alt=-12.0, morning=(o["sky"] == "dawn"))
            else:
                alt = np.full_like(g["ra_date"], 90.0)
            sk.append(alt); jds.append(jd_tt)
        out.append(dict(ra=np.array(ra, dtype=np.float32), dec=np.array(dec, dtype=np.float32),
                        elong=np.array(el, dtype=np.float32), mag=np.array(mg, dtype=np.float32),
                        skyalt=np.array(sk, dtype=np.float32), jd=np.array(jds)))
    return out


_region_cache = {}


def region(pos, jd):
    """('mansion', lo, hi) RA interval of date or ('asterism', ra, dec, radius) at jd.

    The region is computed at the epoch of the observation itself and cached by
    (position, epoch rounded to 0.01 d).  (An earlier version cached it per
    century at the first epoch requested, which made the result depend on the
    order of evaluation by up to 1.7 deg of precession.)"""
    key = (pos, round(float(jd), 2))
    r = _region_cache.get(key)
    if r is None:
        kind, name = pos
        if kind == "mansion":
            lo, hi = mansions.mansion_ra_range(name, jd)
            r = ("mansion", lo, hi)
        else:
            a_ra, a_dec, a_rad = mansions.asterism_region(name, jd)
            r = ("asterism", a_ra, a_dec, a_rad)
        _region_cache[key] = r
    return r


def pos_ok(geo, pos, slop=SLOP, dra=0.0):
    """Position test; dra rotates the recorded region by +dra deg in RA (track-rotated null)."""
    reg = region(pos, float(geo["jd"][0]))
    ra = geo["ra"] - dra if dra else geo["ra"]
    if reg[0] == "mansion":
        lo, hi = reg[1] - slop, reg[2] + slop
        w = (hi - lo) % 360.0
        return ((ra - lo) % 360.0) <= w
    _, a_ra, a_dec, a_rad = reg
    s = astro.ang_sep(ra, geo["dec"], a_ra, a_dec)
    return s <= a_rad + slop


def obs_ok(geo, pos, min_elong=15.0, mag_limit=4.0, dM1=0.0, slop=SLOP, sky_alt=2.0, dra=0.0):
    """Boolean (nT,) : some date offset satisfies position, elongation, brightness and sky."""
    ok = pos_ok(geo, pos, slop, dra) & (geo["elong"] >= min_elong) & (geo["mag"] + dM1 <= mag_limit) & \
        (geo["skyalt"] >= sky_alt)
    return ok.any(axis=0)


def min_ok_for(n):
    return n if n <= 2 else max(2, math.ceil(0.6 * n))


def grade_pair(oks, step, window_days):
    """oks: (n_obs, nT) booleans for one (event, comet).  Returns dict or None (no fit)."""
    n = oks.shape[0]
    nok = oks.sum(axis=0)
    comb = nok >= min_ok_for(n)
    if not comb.any():
        return None
    best = int(nok[comb].max())
    return dict(n_ok=best, full=best == n, wf=comb.sum() * step / window_days, ndays=comb.sum() * step)


def grade_event(pairs):
    """pairs: list of grade_pair results (None removed) for one event.
    PLAUSIBLE-level: some comet with >= 3 observations satisfied.
    STRONG-level  : some comet with >= 3 satisfied and window fraction <= 1e-3.
    STRONG-rule   : STRONG-level, all observations satisfied and no other comet fits fully."""
    fits = [p for p in pairs if p is not None]
    nfull = sum(1 for p in fits if p["full"])
    plaus = any(p["n_ok"] >= 3 for p in fits)
    strong = any(p["n_ok"] >= 3 and p["wf"] <= 1e-3 for p in fits)
    strong_rule = any(p["n_ok"] >= 3 and p["wf"] <= 1e-3 and p["full"] for p in fits) and nfull == 1
    return dict(n_fit=len(fits), n_full=nfull, plaus=plaus, strong=strong, strong_rule=strong_rule)


def t_grid(cd, jd_first, jd_last, step=2.0):
    lo, hi = max(cd["lo"], jd_first - 365), min(cd["hi"], jd_last + 365)
    return np.arange(lo, hi + step / 2, step)


# ------------------------------------------------------------------ dark-sky altitude
def dark_max_alt(ra, dec, sun_ra, sun_dec, lat, sun_limit=-12.0, part=None):
    """Maximum altitude (deg) of an object (RA/Dec of date) over one sidereal day,
    restricted to moments with the Sun below sun_limit; part='dawn' keeps the
    morning half-night (Sun hour angle 180..360), 'dusk' the evening half."""
    lst = np.arange(0.0, 360.0, 1.0)
    phi = math.radians(lat)
    Hs = (lst - sun_ra) % 360.0
    sd = math.radians(sun_dec)
    s_alt = np.degrees(np.arcsin(math.sin(phi) * math.sin(sd) + math.cos(phi) * math.cos(sd) * np.cos(np.radians(Hs))))
    m = s_alt <= sun_limit
    if part == "dawn":
        m &= Hs >= 180.0
    elif part == "dusk":
        m &= Hs < 180.0
    if not m.any():
        return -90.0
    H = np.radians(lst[m] - ra)
    d = math.radians(dec)
    alt = np.degrees(np.arcsin(math.sin(phi) * math.sin(d) + math.cos(phi) * math.cos(d) * np.cos(H)))
    return float(alt.max())
