"""Minimal reader for the JPL DE406 long-span ephemeris (-3000 .. +3000).

ssd.jpl.nasa.gov is not reachable from this environment, but the PyPI package
``de406`` (Brandon Rhodes, 1997.1) contains the raw DE406 Chebyshev
coefficients as .npy arrays.  The arrays for the Sun, Earth-Moon barycentre
and the planets (Mercury and Moon omitted to save space) were copied to
``ephem_de406/`` next to this file.  If that folder is missing, run::

    pip download --no-deps de406 -d /tmp/de406 && tar xzf /tmp/de406/de406-*.tar.gz
    # then copy de406-1997.1/de406/jpl-*.npy into ephem_de406/ and
    # python -c "import numpy as np; c=np.load('constants.npy');
    #   np.savez('constants.npz', names=[k.decode() for k,v in c], values=[v for k,v in c])"

Output frame: ICRF/EQJ2000, units AU (or AU/day), barycentric.  Time
argument: TDB Julian date (TT is fine).

Earth: we use the Earth-Moon barycentre (EMB).  The geocentre differs by
<= 4700 km (3e-5 AU), i.e. < 0.02 deg parallax even for a comet at 0.1 AU,
which is negligible for this application.
"""
from __future__ import annotations

import os
import numpy as np

_DIR = os.environ.get("DE406_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "ephem_de406"))
_cache: dict = {}
_const = None


def _constants():
    global _const
    if _const is None:
        z = np.load(os.path.join(_DIR, "constants.npz"), allow_pickle=False)
        _const = dict(zip([str(n) for n in z["names"]], [float(v) for v in z["values"]]))
    return _const


def _load(name):
    a = _cache.get(name)
    if a is None:
        a = np.load(os.path.join(_DIR, f"jpl-{name}.npy"), mmap_mode="r", allow_pickle=False)
        _cache[name] = a
    return a


def _cheb(name, tdb, deriv=False):
    c = _constants()
    sets = _load(name)
    nset, _, ncoef = sets.shape
    ja, jo = c["jalpha"], c["jomega"]
    span = (jo - ja) / nset
    tdb = np.atleast_1d(np.asarray(tdb, dtype=float))
    idx, off = np.divmod(tdb - ja, span)
    idx = idx.astype(int)
    if (idx < 0).any() or (idx > nset).any():
        raise ValueError(f"DE406 covers JD {ja} .. {jo}")
    om = idx == nset
    idx[om] -= 1
    off[om] += span
    coef = np.asarray(sets[idx])                      # (n,3,ncoef)
    t1 = 2.0 * off / span - 1.0
    T = np.empty((ncoef, len(tdb)))
    T[0] = 1.0
    T[1] = t1
    for k in range(2, ncoef):
        T[k] = 2 * t1 * T[k - 1] - T[k - 2]
    pos = np.einsum("nak,kn->na", coef, T)
    if not deriv:
        return pos
    dT = np.empty_like(T)
    dT[0] = 0.0
    dT[1] = 1.0
    if ncoef > 2:
        dT[2] = 4 * t1
    for k in range(3, ncoef):
        dT[k] = 2 * t1 * dT[k - 1] - dT[k - 2] + 2 * T[k - 1]
    dT *= 2.0 / span
    vel = np.einsum("nak,kn->na", coef, dT)
    return pos, vel


def position(name, tdb):
    """Barycentric position (AU, EQJ2000) of 'sun','earthmoon','venus','mars',
    'jupiter','saturn','uranus','neptune'."""
    return _cheb(name, tdb) / _constants()["AU"]


def position_velocity(name, tdb):
    au = _constants()["AU"]
    p, v = _cheb(name, tdb, deriv=True)
    return p / au, v / au


def earth_helio_de406(tdb):
    """Heliocentric EMB position, AU, EQJ2000, shape (n,3)."""
    return position("earthmoon", tdb) - position("sun", tdb)


def gm(name):
    """GM in AU^3/day^2 (DE406 constants)."""
    c = _constants()
    key = {"sun": "GMS", "mercury": "GM1", "venus": "GM2", "earthmoon": "GMB", "mars": "GM4",
           "jupiter": "GM5", "saturn": "GM6", "uranus": "GM7", "neptune": "GM8"}[name]
    return c[key]
