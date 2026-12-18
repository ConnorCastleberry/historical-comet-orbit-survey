"""Backward N-body integration of a comet to its previous perihelion passages.

Sun + Venus + Earth-Moon barycentre + Mars + Jupiter + Saturn + Uranus +
Neptune (Mercury's mass is added to the Sun), initial planet states from
DE406 at the comet's osculating epoch, integrator IAS15 (rebound).
Non-gravitational forces are ignored (they shift Halley's T by ~4 days per
revolution; for long-period comets they are usually unknown).

The comet's heliocentric osculating elements at epoch (JPL SBDB) are
converted to a barycentric state and integrated backward; perihelion
passages are detected as minima of the heliocentric distance and refined.

Clones: the period uncertainty is mapped by integrating clones whose
velocity at epoch is rescaled so that the osculating period becomes
P + k*sigma_P (k = -3, -1, +1, +3), keeping the position.  This turns the
1-sigma / 3-sigma period uncertainty into a window for each previous T
that already includes the planetary perturbations (which for long-period
comets dominate the difference between the osculating heliocentric period
at perihelion and the real interval between passages).
"""
from __future__ import annotations

import os
import math
import numpy as np
import rebound

import astro
import ephem

PLANETS = ["venus", "earthmoon", "mars", "jupiter", "saturn", "uranus", "neptune"]


def _make_sim(jd0):
    sim = rebound.Simulation()
    sim.G = 1.0                                     # masses are GM in AU^3/day^2
    sp, sv = ephem.position_velocity("sun", [jd0])
    msun = ephem.gm("sun") + ephem._constants()["GM1"]
    sim.add(m=msun, x=sp[0, 0], y=sp[0, 1], z=sp[0, 2], vx=sv[0, 0], vy=sv[0, 1], vz=sv[0, 2])
    for p in PLANETS:
        pp, pv = ephem.position_velocity(p, [jd0])
        sim.add(m=ephem.gm(p), x=pp[0, 0], y=pp[0, 1], z=pp[0, 2], vx=pv[0, 0], vy=pv[0, 1], vz=pv[0, 2])
    sim.N_active = sim.N
    sim.integrator = "ias15"
    sim.t = jd0
    return sim, sp[0], sv[0]


def _helio(sim, k):
    s = sim.particles[0]; c = sim.particles[k]
    return (np.array([c.x - s.x, c.y - s.y, c.z - s.z]), np.array([c.vx - s.vx, c.vy - s.vy, c.vz - s.vz]))


def integrate_back(el, jd_stop, period_factors=(1.0,), max_passages=3):
    """Integrate comet (dict with q,e,i,om,w,tp,epoch[,per_y]) backward.

    period_factors: multiply the epoch osculating period by these factors
    (clones).  Returns list (per clone) of lists of perihelion dicts
    {T, q, e, i, om, w, P_osc_yr}.
    """
    jd0 = el.get("epoch") or el["tp"]
    jd0 = float(jd0)
    r0, v0 = astro.elements_to_state(el["q"], el["e"], el["i"], el["om"], el["w"], el["tp"], jd0,
                                     mu=ephem.gm("sun"))
    mu = ephem.gm("sun")
    out = []
    for fac in period_factors:
        v = v0.copy()
        if fac != 1.0 and el["e"] < 1:
            a = el["q"] / (1 - el["e"])
            a2 = a * fac ** (2.0 / 3.0)
            rn = np.linalg.norm(r0)
            v2 = mu * (2 / rn - 1 / a2)
            v = v0 / np.linalg.norm(v0) * math.sqrt(max(v2, 1e-30))
        sim, sp, sv = _make_sim(jd0)
        sim.add(m=0.0, x=r0[0] + sp[0], y=r0[1] + sp[1], z=r0[2] + sp[2],
                vx=v[0] + sv[0], vy=v[1] + sv[1], vz=v[2] + sv[2])
        kc = sim.N - 1
        sim.dt = -1.0
        passages = []
        t = jd0
        rprev = None; rprev2 = None
        # if we start right at/after perihelion, the first detected minimum may be the
        # current passage itself; we skip minima within 0.3*P_now of the catalogue tp.
        while t > jd_stop and len(passages) < max_passages:
            rv, vv = _helio(sim, kc)
            r = np.linalg.norm(rv)
            h = min(max(0.5, 0.01 * r ** 1.5 * 365.25), 3000.0)
            t_new = max(t - h, jd_stop)
            sim.integrate(t_new, exact_finish_time=1)
            rv2, vv2 = _helio(sim, kc)
            rdot = np.dot(rv2, vv2)
            # backward in time: perihelion crossed when rdot changes from >0 (outbound at t) to <0 (inbound at t_new)
            rdot_old = np.dot(rv, vv)
            if rdot_old > 0 and rdot <= 0 and np.linalg.norm(rv2) < 30:
                # refine: osculating elements at the inbound point give tp accurately
                elx = astro.state_to_elements(rv2, vv2, mu=mu + 0.0, jd=sim.t)
                # step to near tp and recompute for accuracy
                if math.isfinite(elx["tp"]) and abs(elx["tp"] - sim.t) < 200:
                    sim.integrate(elx["tp"], exact_finish_time=1)
                    rv3, vv3 = _helio(sim, kc)
                    elx = astro.state_to_elements(rv3, vv3, mu=mu, jd=sim.t)
                    # P from barycentric energy (more meaningful for LPCs) : approximate
                P_now = (el["q"] / (1 - el["e"])) ** 1.5 * 365.25 if el["e"] < 1 else 1e9
                if abs(elx["tp"] - el["tp"]) > min(0.3 * P_now, 3650.0):
                    passages.append(dict(T=elx["tp"], q=elx["q"], e=elx["e"], i=elx["i"], om=elx["om"],
                                         w=elx["w"], P_osc_yr=elx["P_yr"]))
                # move safely to the inbound leg before continuing backward
                sim.integrate(min(sim.t, elx["tp"] if math.isfinite(elx["tp"]) else sim.t) - 2.0,
                              exact_finish_time=1)
            t = sim.t
        out.append(passages)
    return out


def original_period(el):
    """Barycentric osculating period (yr) at epoch - a quick proxy for the
    'original' orbit; for comparison with the heliocentric one."""
    jd0 = float(el.get("epoch") or el["tp"])
    r0, v0 = astro.elements_to_state(el["q"], el["e"], el["i"], el["om"], el["w"], el["tp"], jd0,
                                     mu=ephem.gm("sun"))
    sp, sv = ephem.position_velocity("sun", [jd0])
    mtot = ephem.gm("sun") + sum(ephem.gm(p) for p in PLANETS) + ephem._constants()["GM1"]
    rb = r0 + sp[0]; vb = v0 + sv[0]
    en = np.dot(vb, vb) / 2 - mtot / np.linalg.norm(rb)
    if en >= 0:
        return float("inf")
    a = -mtot / (2 * en)
    return 2 * math.pi * math.sqrt(a ** 3 / mtot) / 365.25


if __name__ == "__main__":
    import time
    # Halley 1986 J2000 elements (Yeomans), epoch near perihelion
    hal = dict(q=0.587104, e=0.967277, i=162.2627, om=58.4201, w=111.3325, tp=2446470.9589, epoch=2446470.5)
    t0 = time.time()
    res = integrate_back(hal, astro.jd_from_calendar(1000, 1, 1), max_passages=12)
    print("time", time.time() - t0)
    for p in res[0]:
        print(astro.fmt_jd(p["T"], True), round(p["q"], 4), round(p["i"], 2), round(p["om"], 2), round(p["w"], 2), round(p["P_osc_yr"], 2))
