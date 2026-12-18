"""Validation of match.py on historical cases with published perihelion times.

Run: python validate.py > ../validation_output.txt
For each case we
  1. N-body-integrate the modern orbit back (nbody.py, no non-grav forces)
     to get (a) a predicted T and (b) the osculating orientation at that
     return;
  2. scan T over published_T +- 2 yr (step 0.5 d) with match.py using
     (A) the modern catalogue orientation (pure fixed-orientation model) and
     (B) the N-body orientation for that return;
  3. report the allowed T interval(s), best T, and the offset from the
     published T.
"""
import os
import math
import sys

import numpy as np

import astro
import match
import nbody
from match import Observation as O

LAT_CHANGAN = 34.3
LAT_KAIFENG = 34.8
LAT_DADU = 39.9   # Beijing (Yuan capital)

CASES = []

# ---------------------------------------------------------------- Halley 837
CASES.append(dict(
    comet="1P/Halley", label="Halley 837 (Jiu Tang shu daily log)", min_ok=7,
    T_pub=astro.jd_from_calendar(837, 2, 28.27), T_pub_src="Yeomans & Kiang 1981: 837 Feb 28.27",
    obs=[
        O("837-03-22", mansion="危", du=0, sky="dawn_east", lat=LAT_CHANGAN, lon=108.9, label="03-22 丙午 危0 dawn E"),
        O("837-03-29", mansion="危", du=8, lat=LAT_CHANGAN, lon=108.9, label="03-29 癸丑 危8"),
        O("837-04-05", mansion="虛", du=3.5, lat=LAT_CHANGAN, lon=108.9, label="04-05 庚申 虛3.5"),
        O("837-04-06", mansion="虛", du=1.5, lat=LAT_CHANGAN, lon=108.9, label="04-06 辛酉 虛1.5"),
        O("837-04-07", mansion="女", du=9, lat=LAT_CHANGAN, lon=108.9, label="04-07 壬戌 女9"),
        O("837-04-08", mansion="女", du=4, lat=LAT_CHANGAN, lon=108.9, label="04-08 癸亥 女4"),
        O("837-04-09", mansion="斗", du=10, lat=LAT_CHANGAN, lon=108.9, label="04-09 甲子 斗10"),
        O("837-04-11", mansion="亢", du=7, lat=LAT_CHANGAN, lon=108.9, label="04-11 丙寅 亢7"),
        O("837-04-13", mansion="張", du=14, lat=LAT_CHANGAN, lon=108.9, label="04-13 戊辰 張14"),
        O("837-04-28", mansion="張", du=7, lat=LAT_CHANGAN, lon=108.9, mag_limit=6.0, label="04-28 癸未 張7 (right of 軒轅), faint 3 chi"),
    ]))

# ---------------------------------------------------------------- Halley 1066
CASES.append(dict(
    comet="1P/Halley", label="Halley 1066 (Song shi)",
    T_pub=astro.jd_from_calendar(1066, 3, 20.9), T_pub_src="Yeomans & Kiang 1981: 1066 Mar 20.9",
    obs=[
        O("1066-04-02", mansion="室", sky="dawn_east", lat=LAT_KAIFENG, lon=114.3, label="04-02 己未 營室, dawn E"),
        O("1066-04-24", sky="dusk_west", lat=LAT_KAIFENG, lon=114.3, label="04-24 辛巳 dusk NW"),
    ]))

# ---------------------------------------------------------------- Swift-Tuttle 188
CASES.append(dict(
    comet="109P/Swift-Tuttle", label="Swift-Tuttle 188 (Hou Han shu: 中平五年六月丁卯 客星出貫索, 西南行入天市, 至尾而消)",
    T_pub=astro.jd_from_calendar(188, 7, 10), T_pub_src="Yau, Yeomans & Weissman 1994: 188 Jul 10",
    obs=[
        O("188-07-28", asterism="貫索", sky=None, lat=34.7, lon=112.4, label="07-28 丁卯 出貫索"),
    ]))

# ---------------------------------------------------------------- Swift-Tuttle -68
# No verified record text available offline: visibility/brightness check only
CASES.append(dict(
    comet="109P/Swift-Tuttle", label="Swift-Tuttle -68 (69 BC) - geometry/visibility check only",
    T_pub=astro.jd_from_calendar(-68, 8, 27), T_pub_src="Yau, Yeomans & Weissman 1994: -68 Aug 27",
    obs=[],
))

# ---------------------------------------------------------------- Tempel-Tuttle 1366
CASES.append(dict(
    comet="55P/Tempel-Tuttle", label="Tempel-Tuttle 1366 (Yuan shi measured positions)", min_ok=4,
    T_pub=None, T_pub_src="Yeomans 1981 (Icarus 47, 492): perihelion 1366 Oct (Earth approach 0.023 AU Oct 26)",
    obs=[
        O("1366-10-25", ra=183.86, dec=57.03, frame="j2000", radius=6.0, lat=LAT_DADU, lon=116.4, label="10-25 庚子 beside δ UMa (權)"),
        O("1366-10-26", mansion="尾", du=18.5, lat=LAT_DADU, lon=116.4, label="10-26 辛丑 尾18.50"),
        O("1366-10-27", mansion="女", du=2.5, lat=LAT_DADU, lon=116.4, label="10-27 壬寅 女2.50"),
        O("1366-10-28", mansion="女", du=9.9, lat=LAT_DADU, lon=116.4, label="10-28 癸卯 女9.90"),
        O("1366-10-29", mansion="虛", du=0.8, lat=LAT_DADU, lon=116.4, label="10-29 甲辰 虛0.80"),
    ]))

# ---------------------------------------------------------------- Ikeya-Zhang 1661
CASES.append(dict(
    comet="153P/Ikeya-Zhang", label="Ikeya-Zhang 1661 (Hevelius: discovered 1661 Feb 3 Greg = Jan 24 Jul, morning sky)",
    T_pub=astro.jd_from_calendar(1661, 1, 27, calendar="gregorian"),
    T_pub_src="Nakano 2002 / Hasegawa & Nakano: 1661 Jan 27 (Greg) = Jan 17 (Jul)",
    obs=[
        O("1661-02-03", sky="dawn", lat=54.35, lon=18.65, mag_limit=4.0, label="1661-02-03 Greg (=Jan 24 Jul) dawn, Danzig"),
    ]))


# time of night is not recorded: allow +-6 h for comets that passed close to Earth
for _cs in CASES:
    if _cs["comet"] in ("1P/Halley", "55P/Tempel-Tuttle") and _cs["label"].startswith(("Halley 837", "Tempel")):
        for _o in _cs["obs"]:
            _o.date_tol_days = 0.25
            _o.date_step = 0.05
CASES[4]["obs"][-1].mag_limit = 5.0


def nbody_returns(c, n_target_jd, max_passages=40):
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c.get("epoch") or c["tp"])
    res = nbody.integrate_back(el, n_target_jd - 3 * 365.25 * (c["per_y"] or 100) / 4, max_passages=max_passages)[0]
    best = min(res, key=lambda p: abs(p["T"] - n_target_jd)) if res else None
    return best, res


def run_case(case, out):
    c = match.load_comet(case["comet"])
    rows = [r for r in match.load_elements() if r["name"] == c["name"]][0]
    c["epoch"] = float(rows["epoch"]) if rows.get("epoch") else c["tp"]
    out(f"\n## {case['label']}\n")
    Tpub = case["T_pub"]
    Tref = Tpub
    if Tref is None:
        Tref = astro.parse_date(case["obs"][0].date)
    nb, allp = nbody_returns(c, Tref)
    if nb:
        out(f"- N-body (no NG) predicted return: T = {astro.fmt_jd(nb['T'], True)}  "
            f"(q={nb['q']:.4f}, e={nb['e']:.5f}, i={nb['i']:.2f}, Ω={nb['om']:.2f}, ω={nb['w']:.2f})")
    if Tpub is not None:
        out(f"- Published T: {astro.fmt_jd(Tpub, True)}  [{case['T_pub_src']}]")
        if nb:
            out(f"- N-body minus published: {nb['T'] - Tpub:+.1f} d")
    else:
        out(f"- Published: {case['T_pub_src']}")
    if not case["obs"]:
        # geometry check at published T
        for dd in (-60, -30, 0, 15, 30, 45, 60):
            jd = Tpub + dd
            g = astro.comet_geometry(c["q"], c["e"], nb["i"], nb["om"], nb["w"], [Tpub], float(astro.ut_to_tt(jd)))
            m = astro.comet_magnitude(c["M1"], g["r"], g["delta"])
            from mansions import mansion_of
            ms = mansion_of(float(g["ra_date"][0]), jd)
            out(f"    {astro.fmt_jd(jd)}: RA {g['ra_date'][0]:6.1f} Dec {g['dec_date'][0]:+5.1f} "
                f"({ms[0]}+{ms[1]:.0f}du) elong {g['elong'][0]:5.1f} r {g['r'][0]:.2f} Δ {g['delta'][0]:.2f} m≈{m[0]:.1f}")
        return dict(case=case["label"], status="geometry only")
    centre = Tpub if Tpub is not None else nb["T"]
    lo, hi = centre - 730, centre + 730
    summary = {}
    for tag, orient in (("A: modern orientation (fixed)", (c["i"], c["om"], c["w"])),
                        ("B: N-body orientation at this return", (nb["i"], nb["om"], nb["w"]))):
        cc = dict(c); cc["i"], cc["om"], cc["w"] = orient
        if tag.startswith("B"):
            cc["q"], cc["e"] = nb["q"], nb["e"]
        res = match.scan(cc, case["obs"], lo, hi, step=0.5, min_ok=case.get("min_ok"))
        out(f"\n### {tag}: i={orient[0]:.2f} Ω={orient[1]:.2f} ω={orient[2]:.2f}\n")
        out("```")
        out(match.describe(res, top=3))
        if Tpub is not None:
            out(f"-- diagnostics at the published T ({astro.fmt_jd(Tpub, True)}):")
            out(match.diagnose(cc, case["obs"], Tpub))
        out("```")
        if res["solutions"]:
            s = res["solutions"][0]
            width = sum(1 for _ in [0])
            allowed = res["mask"].sum() * 0.5
            msg = f"best T {s['T_best_str']}"
            if Tpub is not None:
                msg += f" ({s['T_best'] - Tpub:+.1f} d from published); published T inside an allowed interval: " \
                       f"{any(x['T_start'] - 0.5 <= Tpub <= x['T_end'] + 0.5 for x in res['solutions'])}"
            msg += f"; total allowed T = {allowed:.1f} d of {hi - lo:.0f} d scanned in {res['n_solutions']} interval(s)"
            out("- " + msg)
            summary[tag] = (s["T_best"], allowed, res["n_solutions"])
        else:
            out(f"- no solution; least-mismatch T {astro.fmt_jd(res['best_any_T'], True)}")
            summary[tag] = (res["best_any_T"], 0, 0)
    return dict(case=case["label"], nb=nb, summary=summary, Tpub=Tpub)


def synthetic_test(out):
    """Generate positions from a known T for a long-period comet, round them
    to mansion/du like a Chinese record, and recover T."""
    out("\n## Synthetic test: C/1861 J1 (Great comet) at a fictitious return T0 = 1452-06-01\n")
    c = match.load_comet("C/1861 J1")
    T0 = astro.jd_from_calendar(1452, 6, 1)
    from mansions import mansion_of
    obs = []
    for dd in (5, 12, 20):
        jd = T0 + dd
        g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], [T0], float(astro.ut_to_tt(jd)))
        ms = mansion_of(float(g["ra_date"][0]), jd)
        du = round(ms[1])
        obs.append(O(jd, mansion=ms[0], du=du, label=f"+{dd}d {ms[0]}{du} (dec {g['dec_date'][0]:+.0f})"))
    res = match.scan(c, obs, T0 - 3650, T0 + 3650, step=0.5)
    out("```")
    out(match.describe(res, top=5))
    out("```")
    if res["solutions"]:
        out(f"- recovered best T offset: {res['solutions'][0]['T_best'] - T0:+.1f} d; "
            f"allowed total {res['mask'].sum() * 0.5:.1f} d out of 7300 d scanned, "
            f"{res['n_solutions']} interval(s)")


def main():
    lines = []
    def out(s=""):
        print(s); lines.append(s)
    out("# Validation output (generated by code/validate.py)")
    results = [run_case(cs, out) for cs in CASES]
    synthetic_test(out)
    return results


if __name__ == "__main__":
    main()
