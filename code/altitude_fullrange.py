"""Pre-1501 dark-sky altitude rule applied at every perihelion time T of the fitted range,
for the five events that fail it at the graded T (altitude_pre1500.py).

The rule is altitude_pre1500.test_fit, unchanged: no satisfied position below 10 deg and at
least min_ok(n) of the n dated sightings at 10 deg or more (Sun below -12 deg).

Two definitions of the "fitted T range" are used:
 (A) the range recorded by the grading fit itself (T_range_fit of the match row for 607,
     905, 1080; the match drivers encoded observations by hand and are not in the repo);
     for the review events 149 and 110 BC, (B) is the definition;
 (B) a rebuild with the uniform encoding over a wide window: T at which at least
     min_ok(n_pos) of the positions are satisfied (position, elongation >= 15, m <= 4).
110 BC is also run under the autumn-date reading of Section 3.2 (logic of
altitude_check.py of the long-period-comet repository).

Run from the repository root:  python3 code/altitude_fullrange.py > data/derived/altitude_fullrange.out
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import altitude_pre1500 as A  # noqa: E402
import astro  # noqa: E402
import uniform_obs as U  # noqa: E402

STEP = 0.25
J = astro.parse_date
RET, PER = A.load_returns(), A.periodic_passages()
BY = {}
for r in U.load_records():
    BY.setdefault(r["event"], []).append(r)


def grid(lo, hi):
    return np.arange(J(lo), J(hi) + 1e-6, STEP)


def ranges(T, ok):
    idx = np.flatnonzero(ok)
    if not len(idx):
        return "none"
    brk = np.flatnonzero(np.diff(idx) > 1)
    f = lambda j: astro.fmt_jd(T[j], True)
    return "; ".join(f"{f(a)} .. {f(b)}" for a, b in zip(np.r_[idx[0], idx[brk + 1]], np.r_[idx[brk], idx[-1]]))


def run(eid, comet, n, T):
    res = [A.test_fit(eid, comet, n, astro.fmt_jd(t, True), BY, RET, PER) for t in T]
    alts = [[(a.rsplit(":", 1)[0], int(a.rsplit(":", 1)[1])) for a in r["alts"].split()] for r in res]
    labels = [a[0] for a in alts[0]]
    alt = np.array([[a[1] for a in row] for row in alts])
    ok = np.array([r["result"] == "pass" for r in res])
    fit = np.array([r["n_pos_sat"] >= U.min_ok_for(r["n_pos"]) for r in res])
    return res, labels, alt, ok, fit


def show(title, T, mask, res, labels, alt, ok):
    print(f"  {title}: {mask.sum()} T steps; {ranges(T, mask)}")
    if not mask.any():
        return
    p = mask & ok
    print(f"    pass altitude rule: {p.sum()} of {mask.sum()} steps; {ranges(T, p)}")
    print("    per sighting (* = has position): max alt over range (rounded deg); steps with alt >= 10")
    for k, lab in enumerate(labels):
        print(f"      #{k + 1} {lab}: {alt[mask, k].max()}; {(alt[mask, k] >= 10).sum()}")
    sel = [res[i] for i in np.flatnonzero(mask)]
    print(f"    satisfied positions per step {min(r['n_pos_sat'] for r in sel)}-{max(r['n_pos_sat'] for r in sel)} of {sel[0]['n_pos']}; "
          f"dates >= 10 deg per step {min(r['n_alt_ok'] for r in sel)}-{max(r['n_alt_ok'] for r in sel)} of {sel[0]['n_dates']} "
          f"(need {U.min_ok_for(sel[0]['n_dates'])}); steps with a satisfied position below 10 deg: {sum(r['n_pos_sat_low'] > 0 for r in sel)}")


# event, label, comet, n, graded T, recorded fitted ranges (A), wide window (B)
EVENTS = [
    ("E0054", "110 BC", "C/1858 L1 (Donati)", 1, "-109-07-28.0", [], ("-110-12-01", "-108-03-01")),
    ("E0113", "AD 149", "C/1807 R1 (Great comet)", 1, "0149-09-23.0", [], ("0149-03-01", "0150-04-01")),
    ("E0264", "AD 607", "1P/Halley", 18, "0607-04-19.00",
     [("5/5 ranges of E500-24", [("0607-03-12", "0607-03-22"), ("0607-04-08", "0607-05-02")]),
      ("path-only 4/5 range of E500-24", [("0607-03-11", "0607-05-26")])], ("0606-10-01", "0607-11-30")),
    ("E0352", "AD 905", "C/1855 L1 (Donati)", 3, "0905-05-19.25",
     [("T_range_fit of E0905", [("0905-05-15.25", "0905-05-20.00")])], ("0904-11-01", "0905-12-01")),
    ("E0422", "AD 1080", "C/1936 O1 (Kaho-Kozik-Lis)", 1, "1080-07-25.74",
     [("T_range_fit of E1000-40", [("1080-07-22.49", "1080-08-11.99")])], ("1080-01-01", "1081-03-01")),
]

for eid, lab, comet, n, T0, recorded, wide in EVENTS:
    r0 = A.test_fit(eid, comet, n, T0, BY, RET, PER)
    print(f"\n=== {lab} {eid} {comet} n={n}; graded T {T0}: {r0['result']} [{r0['alts']}] pos sat {r0['n_pos_sat']}/{r0['n_pos']}")
    for title, parts in recorded:
        # grid anchored on each recorded start so that the recorded end points are sampled
        T = np.concatenate([grid(a, b) for a, b in parts])
        res, labels, alt, ok, fit = run(eid, comet, n, T)
        show("(A) " + title, T, np.ones(len(T), bool), res, labels, alt, ok)
    T = grid(*wide)
    res, labels, alt, ok, fit = run(eid, comet, n, T)
    show(f"(B) uniform rebuild, window {wide[0]} .. {wide[1]}", T, fit, res, labels, alt, ok)
    print(f"    any T in window passing the altitude function alone (no position-count condition): {ok.sum()} steps; {ranges(T, ok)}")


def look(c, T, jd0, pos):
    jd = jd0 + (21.0 - 108.9 / 15.0) / 24.0
    g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], T, float(astro.ut_to_tt(jd)))
    alt = np.array([U.dark_max_alt(float(a), float(d), g["sun_ra_date"], g["sun_dec_date"], 34.3)
                    for a, d in zip(g["ra_date"], g["dec_date"])])
    mag = astro.comet_magnitude(c["M1"], g["r"], g["delta"])
    geo = dict(ra=g["ra_date"][None, :], dec=g["dec_date"][None, :], jd=np.array([jd]))
    return alt, U.pos_ok(geo, pos)[0] & (g["elong"] >= 15) & (mag <= 4)


c = RET[("C/1858 L1 (Donati)", 1)]
# supplementary: the uniform encoding keeps only the first position of a record, so Santai is not tested above
san = U.canon_position("三台")
T = grid("-109-06-20.50", "-109-07-01.25")
for label, hi in (("within the catalogued months, to -109 Jun 29", "-109-06-29"), ("allowing to -109 Jul 29", "-109-07-29")):
    hit = np.zeros(len(T), bool)
    for d in np.arange(J("-109-05-01"), J(hi) + 1e-6, 1.0):
        hit |= look(c, T, d, san)[1]
    print(f"\n110 BC check, Santai satisfied ({label}), T -109 Jun 20.5 .. Jul 1.25: {hit.sum()} of {len(T)} T steps; {ranges(T, hit)}")

# 905: the graded-fit range with the altitude floor applied to both positions, satisfied or not by the uniform test
T905 = grid("0905-05-15.25", "0905-05-20.00")
res = run("E0352", "C/1855 L1 (Donati)", 3, T905)[0]
strict = np.array([r["result"] == "pass" and min(int(a.split(":")[1]) for a in r["alts"].split() if "*" in a) >= 10 for r in res])
print(f"\n905 check, pass AND both uniform-encoded positions >= 10 deg: {strict.sum()} of {len(T905)} T steps; {ranges(T905, strict)}")

# 110 BC, autumn reading
T = grid("-109-03-01", "-109-12-31")
jing, santai = U.canon_position("井"), U.canon_position("三台")
d1 = np.arange(J("-109-05-29"), J("-109-10-25") + 1e-6, 1.0)
d2 = np.arange(J("-109-05-29"), J("-109-11-24") + 1e-6, 1.0)
x = [look(c, T, d, jing) for d in d1]
y = [look(c, T, d, santai) for d in d2]
a1, s1 = np.array([v[0] for v in x]).T, np.array([v[1] for v in x]).T
a2, s2 = np.array([v[0] for v in y]).T, np.array([v[1] for v in y]).T
print("\n=== 110 BC, autumn reading: Jing any day -109 May 29 .. Oct 25, Santai later; T scanned -109 Mar 1 .. Dec 31")
for lo, hi in ((5, 30), (10, 20)):
    pos = np.zeros(len(T), bool)
    full = np.zeros(len(T), bool)
    m1, m2 = np.full(len(T), -90.0), np.full(len(T), -90.0)
    for k in range(len(d1)):
        sl = slice(k + lo, k + hi + 1)
        both = s1[:, k] & s2[:, sl].any(axis=1)
        pos |= both
        full |= s1[:, k] & (a1[:, k] >= 10) & (s2[:, sl] & (a2[:, sl] >= 10)).any(axis=1)
        m1 = np.where(both, np.maximum(m1, a1[:, k]), m1)
        m2 = np.where(both, np.maximum(m2, np.where(s2[:, sl], a2[:, sl], -90).max(axis=1)), m2)
    print(f"  gap {lo}-{hi} d: fitted (both positions) {pos.sum()} T steps; {ranges(T, pos)}")
    print(f"    pass altitude rule: {full.sum()} steps; {ranges(T, full)}")
    if pos.any():
        print(f"    max dark alt with position satisfied, over fitted T: Jing {m1[pos].max():.0f}, Santai {m2[pos].max():.0f} deg")
