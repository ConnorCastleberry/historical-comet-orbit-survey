"""Core astronomy helpers for the comet back-calculation toolkit.

Everything here is vectorised with numpy.

Conventions
-----------
* Julian Day numbers (JD) are used throughout.  Calendar input is the
  proleptic JULIAN calendar before 1582-10-15 and Gregorian afterwards,
  with ASTRONOMICAL year numbering (1 BC = 0, 2 BC = -1).
* Positions are heliocentric/geocentric vectors in AU in the ICRF/J2000
  mean equator & equinox ("EQJ2000") unless a name says otherwise.
* Orbital elements (q, e, i, Omega, omega) are referred to the J2000
  ecliptic and equinox, as given by JPL SBDB.
* Earth's heliocentric position comes from the JPL DE406 long ephemeris
  (-3000 .. +3000), read directly from the Chebyshev coefficient arrays
  distributed in the PyPI package ``de406`` (see ephem.py).  If those
  files are missing a Meeus low-precision solar theory (~0.01 deg) is used.
* Precession from J2000 to the mean equator/equinox of date uses the
  Vondrak et al. (2011) long-term precession model (erfa.ltpb), which is
  valid over +-200 000 yr, so it is safe for ancient dates.
"""
from __future__ import annotations

import os
import math
import numpy as np

try:
    import erfa  # pyerfa, comes with astropy
except Exception:  # pragma: no cover
    erfa = None

DEG = math.pi / 180.0
K_GAUSS = 0.01720209895          # Gaussian gravitational constant
GM_SUN = K_GAUSS ** 2            # AU^3/day^2
C_AU_PER_DAY = 173.1446326846693
OBL_J2000 = 84381.406 / 3600.0 * DEG   # IAU 2006 obliquity at J2000

# rotation ecliptic J2000 -> equatorial J2000
_ce, _se = math.cos(OBL_J2000), math.sin(OBL_J2000)
R_ECL2EQ = np.array([[1.0, 0.0, 0.0], [0.0, _ce, -_se], [0.0, _se, _ce]])
R_EQ2ECL = R_ECL2EQ.T


# ---------------------------------------------------------------------------
# Calendar / time
# ---------------------------------------------------------------------------
def jd_from_calendar(year, month, day, calendar="auto"):
    """JD (at 0h UT of the given day, i.e. xxx.5) for a civil date.

    year: astronomical numbering.  day may be fractional.
    calendar: 'julian', 'gregorian' or 'auto' (Julian before 1582-10-15).
    """
    year = int(year); month = int(month)
    if calendar == "auto":
        calendar = "gregorian" if (year, month, day) >= (1582, 10, 15) else "julian"
    y, m = year, month
    if m <= 2:
        y -= 1
        m += 12
    if calendar == "gregorian":
        a = math.floor(y / 100)
        b = 2 - a + math.floor(a / 4)
    else:
        b = 0
    return math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + day + b - 1524.5


def calendar_from_jd(jd, calendar="auto"):
    """Inverse of jd_from_calendar -> (year, month, day_with_fraction)."""
    jd = float(jd) + 0.5
    z = math.floor(jd)
    f = jd - z
    if calendar == "auto":
        calendar = "gregorian" if z >= 2299161 else "julian"
    if calendar == "gregorian":
        alpha = math.floor((z - 1867216.25) / 36524.25)
        a = z + 1 + alpha - math.floor(alpha / 4)
    else:
        a = z
    b = a + 1524
    c = math.floor((b - 122.1) / 365.25)
    d = math.floor(365.25 * c)
    e = math.floor((b - d) / 30.6001)
    day = b - d - math.floor(30.6001 * e) + f
    month = e - 1 if e < 14 else e - 13
    year = c - 4716 if month > 2 else c - 4715
    return int(year), int(month), day


def parse_date(s):
    """'YYYY-MM-DD' (astronomical year, may be negative) -> JD at 0h."""
    s = str(s).strip()
    neg = s.startswith("-")
    parts = s.lstrip("-").split("-")
    y = int(parts[0]) * (-1 if neg else 1)
    m = int(parts[1]) if len(parts) > 1 else 7
    d = float(parts[2]) if len(parts) > 2 else (1 if len(parts) > 1 else 1)
    return jd_from_calendar(y, m, d)


def fmt_jd(jd, with_time=False):
    jd = math.floor(float(jd) * 100 + 1e-6) / 100.0
    y, m, d = calendar_from_jd(jd)
    d = math.floor(d * 100 + 1e-6) / 100.0
    if with_time:
        return f"{y:+05d}-{m:02d}-{d:05.2f}"
    return f"{y}-{m:02d}-{int(d):02d}"


def year_from_jd(jd):
    return 2000.0 + (np.asarray(jd) - 2451545.0) / 365.25


def delta_t_seconds(year):
    """TT-UT in seconds, Espenak & Meeus (2006) polynomials (NASA eclipse site).

    Uncertainty at -1000 is ~ +-10 min; irrelevant for comet work but applied
    for completeness.
    """
    y = float(year)
    if y < -500:
        u = (y - 1820) / 100
        return -20 + 32 * u * u
    if y < 500:
        u = y / 100
        return (10583.6 - 1014.41 * u + 33.78311 * u**2 - 5.952053 * u**3
                - 0.1798452 * u**4 + 0.022174192 * u**5 + 0.0090316521 * u**6)
    if y < 1600:
        u = (y - 1000) / 100
        return (1574.2 - 556.01 * u + 71.23472 * u**2 + 0.319781 * u**3
                - 0.8503463 * u**4 - 0.005050998 * u**5 + 0.0083572073 * u**6)
    if y < 1700:
        t = y - 1600
        return 120 - 0.9808 * t - 0.01532 * t**2 + t**3 / 7129
    if y < 1800:
        t = y - 1700
        return 8.83 + 0.1603 * t - 0.0059285 * t**2 + 0.00013336 * t**3 - t**4 / 1174000
    if y < 1860:
        t = y - 1800
        return (13.72 - 0.332447 * t + 0.0068612 * t**2 + 0.0041116 * t**3
                - 0.00037436 * t**4 + 0.0000121272 * t**5 - 0.0000001699 * t**6
                + 0.000000000875 * t**7)
    if y < 1900:
        t = y - 1860
        return 7.62 + 0.5737 * t - 0.251754 * t**2 + 0.01680668 * t**3 - 0.0004473624 * t**4 + t**5 / 233174
    if y < 1920:
        t = y - 1900
        return -2.79 + 1.494119 * t - 0.0598939 * t**2 + 0.0061966 * t**3 - 0.000197 * t**4
    if y < 1941:
        t = y - 1920
        return 21.20 + 0.84493 * t - 0.076100 * t**2 + 0.0020936 * t**3
    if y < 1961:
        t = y - 1950
        return 29.07 + 0.407 * t - t**2 / 233 + t**3 / 2547
    if y < 1986:
        t = y - 1975
        return 45.45 + 1.067 * t - t**2 / 260 - t**3 / 718
    if y < 2005:
        t = y - 2000
        return 63.86 + 0.3345 * t - 0.060374 * t**2 + 0.0017275 * t**3 + 0.000651814 * t**4 + 0.00002373599 * t**5
    if y < 2050:
        t = y - 2000
        return 62.92 + 0.32217 * t + 0.005589 * t**2
    u = (y - 1820) / 100
    return -20 + 32 * u * u


def ut_to_tt(jd_ut):
    jd_ut = np.asarray(jd_ut, dtype=float)
    yr = float(np.mean(year_from_jd(jd_ut)))
    return jd_ut + delta_t_seconds(yr) / 86400.0


# ---------------------------------------------------------------------------
# Vectors / angles
# ---------------------------------------------------------------------------
def radec_from_vec(v):
    """v[...,3] -> (ra_deg in [0,360), dec_deg)."""
    v = np.asarray(v, dtype=float)
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    ra = np.degrees(np.arctan2(y, x)) % 360.0
    dec = np.degrees(np.arctan2(z, np.hypot(x, y)))
    return ra, dec


def vec_from_radec(ra_deg, dec_deg):
    ra = np.radians(ra_deg); dec = np.radians(dec_deg)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def ang_sep(ra1, dec1, ra2, dec2):
    """Angular separation in degrees (vectorised, haversine)."""
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = (np.sin((dec2 - dec1) / 2) ** 2
         + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2)
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1))))


def wrap180(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


# ---------------------------------------------------------------------------
# Precession (J2000 <-> mean of date), long-term model
# ---------------------------------------------------------------------------
def precession_matrix(jd_tt):
    """Rotation matrix taking EQJ2000 (GCRS) vectors to mean equator & equinox
    of date.  Vondrak et al. 2011 long-term model (valid +-200 kyr)."""
    epj = 2000.0 + (float(jd_tt) - 2451545.0) / 365.25
    if erfa is not None:
        return np.array(erfa.ltpb(epj))
    # fallback: IAU 1976 (Lieske) angles, fine to ~0.1 deg at -1000
    t = (float(jd_tt) - 2451545.0) / 36525.0
    zeta = (2306.2181 * t + 0.30188 * t**2 + 0.017998 * t**3) / 3600 * DEG
    z = (2306.2181 * t + 1.09468 * t**2 + 0.018203 * t**3) / 3600 * DEG
    th = (2004.3109 * t - 0.42665 * t**2 - 0.041833 * t**3) / 3600 * DEG
    def rz(a):
        c, s = math.cos(a), math.sin(a)
        return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    def ry(a):
        c, s = math.cos(a), math.sin(a)
        return np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]])
    return rz(-z) @ ry(th) @ rz(-zeta)


def precess_radec(ra, dec, jd_from, jd_to):
    """Precess RA/Dec (deg) between mean equators of two epochs (JD)."""
    v = vec_from_radec(ra, dec)
    P = precession_matrix(jd_to) @ precession_matrix(jd_from).T
    w = v @ P.T
    return radec_from_vec(w)


def j2000_to_date(ra, dec, jd):
    return precess_radec(ra, dec, 2451545.0, jd)


def date_to_j2000(ra, dec, jd):
    return precess_radec(ra, dec, jd, 2451545.0)


def ecliptic_of_date(ra_date, dec_date, jd):
    """Equatorial of date -> ecliptic (lon, lat) of date, mean obliquity."""
    t = (jd - 2451545.0) / 36525.0
    eps = (84381.406 - 46.836769 * t - 0.0001831 * t**2 + 0.00200340 * t**3) / 3600 * DEG
    v = vec_from_radec(ra_date, dec_date)
    c, s = math.cos(eps), math.sin(eps)
    x = v[..., 0]; y = c * v[..., 1] + s * v[..., 2]; z = -s * v[..., 1] + c * v[..., 2]
    lon = np.degrees(np.arctan2(y, x)) % 360
    lat = np.degrees(np.arcsin(np.clip(z, -1, 1)))
    return lon, lat


# ---------------------------------------------------------------------------
# Sun / Earth
# ---------------------------------------------------------------------------
def _meeus_sun_eqj2000(jd_tt):
    """Geocentric Sun vector (AU, EQJ2000) from Meeus ch.25 (low precision,
    ~0.01 deg), converted from ecliptic of date to J2000 via precession."""
    jd_tt = np.atleast_1d(np.asarray(jd_tt, dtype=float))
    T = (jd_tt - 2451545.0) / 36525.0
    L0 = 280.46646 + 36000.76983 * T + 0.0003032 * T**2
    M = np.radians(357.52911 + 35999.05029 * T - 0.0001537 * T**2)
    e = 0.016708634 - 0.000042037 * T - 0.0000001267 * T**2
    C = ((1.914602 - 0.004817 * T - 0.000014 * T**2) * np.sin(M)
         + (0.019993 - 0.000101 * T) * np.sin(2 * M) + 0.000289 * np.sin(3 * M))
    lon = np.radians(L0 + C)
    nu = M + np.radians(C)
    R = 1.000001018 * (1 - e**2) / (1 + e * np.cos(nu))
    eps = np.radians(23.439291 - 0.0130042 * T)
    out = np.empty((len(jd_tt), 3))
    for k in range(len(jd_tt)):
        v_date = R[k] * np.array([np.cos(lon[k]), np.sin(lon[k]) * np.cos(eps[k]), np.sin(lon[k]) * np.sin(eps[k])])
        out[k] = precession_matrix(jd_tt[k]).T @ v_date
    return out


def earth_helio(jd_tt):
    """Heliocentric Earth (geocentre ~ EMB) position, AU, EQJ2000, shape (n,3)."""
    jd_tt = np.atleast_1d(np.asarray(jd_tt, dtype=float))
    try:
        from ephem import earth_helio_de406
        return earth_helio_de406(jd_tt)
    except Exception:
        return -_meeus_sun_eqj2000(jd_tt)


# ---------------------------------------------------------------------------
# Kepler orbits
# ---------------------------------------------------------------------------
def orbit_basis(i_deg, om_deg, w_deg):
    """P, Q unit vectors (EQJ2000) for ecliptic-J2000 angular elements."""
    i, om, w = np.radians([i_deg, om_deg, w_deg])
    co, so, ci, si, cw, sw = np.cos(om), np.sin(om), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    P = np.array([co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si])
    Q = np.array([-co * sw - so * cw * ci, -so * sw + co * cw * ci, cw * si])
    return R_ECL2EQ @ P, R_ECL2EQ @ Q


def _stumpff_c2c3(psi):
    psi = np.asarray(psi, dtype=float)
    c2 = np.empty_like(psi); c3 = np.empty_like(psi)
    pos = psi > 1e-6; neg = psi < -1e-6; zer = ~(pos | neg)
    sp = np.sqrt(psi[pos]); c2[pos] = (1 - np.cos(sp)) / psi[pos]; c3[pos] = (sp - np.sin(sp)) / sp**3
    sn = np.sqrt(-psi[neg]); c2[neg] = (np.cosh(sn) - 1) / -psi[neg]; c3[neg] = (np.sinh(sn) - sn) / sn**3
    z = psi[zer]; c2[zer] = 0.5 - z / 24 + z * z / 720; c3[zer] = 1 / 6 - z / 120 + z * z / 5040
    return c2, c3


def perifocal_position(q, e, dt_days):
    """(x, y) in the orbital plane (x towards perihelion), AU, for time since
    perihelion dt (days, array).  Elliptic orbits: Kepler's equation solved by
    Newton iteration from Danby's starting value (always converges).
    Parabolic/hyperbolic orbits: universal-variable Newton iteration started
    from Barker's exact parabolic solution."""
    dt = np.atleast_1d(np.asarray(dt_days, dtype=float))
    mu = GM_SUN
    alpha = (1.0 - e) / q              # 1/a
    if alpha > 1e-12:
        a = 1.0 / alpha
        n = math.sqrt(mu * alpha**3)
        M = np.mod(n * dt + math.pi, 2 * math.pi) - math.pi
        E = M + 0.85 * e * np.sign(np.sin(M) + (M == 0) * 1e-300)
        for _ in range(100):
            s, c = np.sin(E), np.cos(E)
            f0 = E - e * s - M
            f1 = 1 - e * c
            f2 = e * s
            d = -f0 / f1
            d = -f0 / (f1 + 0.5 * d * f2)          # Halley step
            E = E + d
            if np.all(np.abs(d) < 1e-14):
                break
        x = a * (np.cos(E) - e)
        y = a * math.sqrt(1 - e * e) * np.sin(E)
        return x, y
    # parabolic / hyperbolic: universal variables, r0 = q, vr0 = 0
    sqmu = math.sqrt(mu)
    W = 3.0 * np.sqrt(mu / (2.0 * q**3)) * dt
    Y = np.cbrt((W + np.sqrt(W * W + 4.0)) / 2.0)
    chi = np.sqrt(2.0 * q) * (Y - 1.0 / Y)
    r0 = q
    for _ in range(200):
        psi = chi * chi * alpha
        c2, c3 = _stumpff_c2c3(psi)
        F = (1 - r0 * alpha) * chi**3 * c3 + r0 * chi - sqmu * dt
        r = chi * chi * c2 + r0 * (1 - psi * c2)
        dchi = F / r
        # damp huge steps (hyperbolic, large |dt|)
        dchi = np.clip(dchi, -0.5 * np.abs(chi) - 1, 0.5 * np.abs(chi) + 1)
        chi = chi - dchi
        if np.all(np.abs(dchi) < 1e-13 * (1 + np.abs(chi))):
            break
    psi = chi * chi * alpha
    c2, c3 = _stumpff_c2c3(psi)
    f = 1 - chi * chi / r0 * c2
    g = dt - chi**3 / sqmu * c3
    v0 = math.sqrt(mu * (1 + e) / q)
    return f * r0, g * v0


def kepler_xyz(q, e, i, om, w, tp, jd):
    """Heliocentric EQJ2000 position (AU), shape broadcast(tp, jd)+(3,)."""
    P, Q = orbit_basis(i, om, w)
    dt = np.asarray(jd, dtype=float) - np.asarray(tp, dtype=float)
    x, y = perifocal_position(q, e, dt.ravel())
    out = np.outer(x, P) + np.outer(y, Q)
    return out.reshape(dt.shape + (3,))


def elements_to_state(q, e, i, om, w, tp, jd, mu=GM_SUN):
    """Heliocentric position & velocity (AU, AU/day, EQJ2000) at jd."""
    P, Q = orbit_basis(i, om, w)
    p = q * (1 + e)
    x, y = perifocal_position(q, e, np.array([jd - tp]))
    r = math.hypot(x[0], y[0])
    nu = math.atan2(y[0], x[0])
    vx = -math.sqrt(mu / p) * math.sin(nu)
    vy = math.sqrt(mu / p) * (e + math.cos(nu))
    return x[0] * P + y[0] * Q, vx * P + vy * Q


def state_to_elements(r, v, mu=GM_SUN, jd=0.0):
    """EQJ2000 state -> ecliptic J2000 elements dict (q,e,i,om,w,tp,a,P_yr)."""
    r = R_EQ2ECL @ np.asarray(r, float); v = R_EQ2ECL @ np.asarray(v, float)
    h = np.cross(r, v); rn = np.linalg.norm(r); hn = np.linalg.norm(h)
    evec = np.cross(v, h) / mu - r / rn
    e = np.linalg.norm(evec)
    i = math.degrees(math.acos(h[2] / hn))
    nvec = np.array([-h[1], h[0], 0.0]); nn = np.linalg.norm(nvec)
    om = math.degrees(math.atan2(nvec[1], nvec[0])) % 360
    w = math.degrees(math.acos(np.clip(np.dot(nvec, evec) / (nn * e), -1, 1)))
    if evec[2] < 0:
        w = 360 - w
    energy = np.dot(v, v) / 2 - mu / rn
    a = -mu / (2 * energy)
    q = hn * hn / mu / (1 + e)
    nu = math.atan2(np.dot(np.cross(evec, r), h) / hn, np.dot(evec, r))
    if e < 1:
        E = 2 * math.atan(math.sqrt((1 - e) / (1 + e)) * math.tan(nu / 2))
        M = E - e * math.sin(E)
        n = math.sqrt(mu / a**3)
        tp = jd - M / n
        P_yr = 2 * math.pi / n / 365.25
    else:
        tp = float("nan"); P_yr = float("nan")
    return dict(q=q, e=e, i=i, om=om, w=w, tp=tp, a=a, P_yr=P_yr)


# ---------------------------------------------------------------------------
# Observing geometry
# ---------------------------------------------------------------------------
def comet_geometry(q, e, i, om, w, tp, jd_tt, earth=None, light_time=True):
    """Geocentric geometry for many perihelion times tp (array) at ONE date jd.

    Returns dict of arrays: ra_j2000, dec_j2000, ra_date, dec_date, r, delta,
    elong (deg), sun_ra_date, sun_dec_date, phase-angle, ecl lon diff
    (comet minus Sun, ecliptic of date; negative = west of Sun = morning sky).
    """
    tp = np.atleast_1d(np.asarray(tp, dtype=float))
    if earth is None:
        earth = earth_helio(np.array([jd_tt]))[0]
    pos = kepler_xyz(q, e, i, om, w, tp, np.full_like(tp, jd_tt))
    geo = pos - earth
    if light_time:
        delta = np.linalg.norm(geo, axis=-1)
        pos = kepler_xyz(q, e, i, om, w, tp, jd_tt - delta / C_AU_PER_DAY)
        geo = pos - earth
    r = np.linalg.norm(pos, axis=-1)
    delta = np.linalg.norm(geo, axis=-1)
    sun = -earth
    R = np.linalg.norm(sun)
    cos_el = (geo @ sun) / (delta * R)
    elong = np.degrees(np.arccos(np.clip(cos_el, -1, 1)))
    cos_ph = np.einsum("ij,ij->i", pos, geo) / (r * delta)
    phase = np.degrees(np.arccos(np.clip(cos_ph, -1, 1)))
    ra, dec = radec_from_vec(geo)
    Pm = precession_matrix(jd_tt)
    rad, decd = radec_from_vec(geo @ Pm.T)
    sra, sdec = radec_from_vec((Pm @ sun)[None, :])
    lon_c, lat_c = ecliptic_of_date(rad, decd, jd_tt)
    lon_s, _ = ecliptic_of_date(sra, sdec, jd_tt)
    return dict(ra_j2000=ra, dec_j2000=dec, ra_date=rad, dec_date=decd, r=r, delta=delta,
                elong=elong, phase=phase, sun_ra_date=float(sra[0]), sun_dec_date=float(sdec[0]),
                dlon=wrap180(lon_c - lon_s), ecl_lat_date=lat_c)


def comet_magnitude(M1, r, delta, n=4.0):
    """Total visual magnitude m = M1 + 5 log10(Delta) + 2.5 n log10(r)."""
    return M1 + 5 * np.log10(delta) + 2.5 * n * np.log10(r)


def twilight_altaz(ra_date, dec_date, sun_ra, sun_dec, lat_deg, sun_alt=-12.0, morning=True):
    """Altitude/azimuth (deg) of objects at the moment the Sun is at sun_alt
    (default -12 deg, nautical twilight) in the morning or evening, at latitude
    lat_deg.  Uses mean-of-date RA/Dec.  Azimuth: 0=N, 90=E."""
    phi = math.radians(lat_deg)
    sd = math.radians(sun_dec)
    cosH = (math.sin(math.radians(sun_alt)) - math.sin(phi) * math.sin(sd)) / (math.cos(phi) * math.cos(sd))
    if cosH > 1:   # sun never gets that high: no twilight (polar night) -> use midnight
        Hs = 180.0
    elif cosH < -1:  # sun never sinks that low (summer, high lat): use lower culmination
        Hs = 180.0
    else:
        Hs = math.degrees(math.acos(cosH))
    if morning:
        Hs = -Hs
    H = np.radians(Hs + (sun_ra - np.asarray(ra_date)))  # LST - RA
    d = np.radians(dec_date)
    alt = np.arcsin(np.sin(phi) * np.sin(d) + np.cos(phi) * np.cos(d) * np.cos(H))
    az = np.arctan2(-np.cos(d) * np.sin(H), np.sin(d) * np.cos(phi) - np.cos(d) * np.cos(H) * np.sin(phi))
    return np.degrees(alt), np.degrees(az) % 360
