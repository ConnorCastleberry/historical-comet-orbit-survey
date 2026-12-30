"""Multi-observation tests of the most promising historic-comet returns (orbits-historic, 2026-12-15).
Each event = hand-coded observations from records/*.csv + records2/*.csv (ids in labels); orientation =
N-body osculating elements of that return (predicted_returns_historic.csv; Kepler/catalogue angles if the
N-body search failed).  T is scanned over the return's 3-sigma window; reports the full fit, the best
k-of-n fit, the window fraction, z vs the N-body T, and for each obs the dark-sky max altitude
(Sun < -12 deg) at T_best, because match.py's mansion test is RA-only.
Run: python3 historic_events.py [event-key ...]  > ../historic_events.out
"""
import csv, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import astro, mansions
from match import Observation as O, scan, evaluate_obs
from match_historic import dark_max_alt

HERE = os.path.dirname(os.path.abspath(__file__))
PRED = os.path.join(HERE, "..", "predicted_returns_historic.csv")
ELEM = os.path.join(HERE, "..", "elements_historic.csv")
KAI = dict(lat=34.8, lon=114.3); CHA = dict(lat=34.3, lon=108.9); LUO = dict(lat=34.7, lon=112.4)
JIAN = dict(lat=32.05, lon=118.8); SEO = dict(lat=37.6, lon=127.0); KYO = dict(lat=35.0, lon=135.8)
CAI = dict(lat=30.05, lon=31.25); MOS = dict(lat=55.75, lon=37.6); GYE = dict(lat=35.8, lon=129.2)
NOV = dict(lat=58.5, lon=31.3); ROM = dict(lat=41.9, lon=12.5); XIA = dict(lat=34.3, lon=108.9)


def comet(name, n):
    el = {r["name"]: r for r in csv.DictReader(open(ELEM, encoding="utf-8"))}
    for r in csv.DictReader(open(PRED, encoding="utf-8")):
        if r["name"].startswith(name) and int(r["n_back"]) == n:
            e = el[r["name"]]
            M1 = float(e["M1"]) if e["M1"] else 6.0
            if r["nbody_q"]:
                q = float(r["nbody_q"]); P = float(r["nbody_P_osc_y"]); ecc = 1 - q / P ** (2 / 3)
                c = dict(name=r["name"], q=q, e=ecc, i=float(r["nbody_i"]), om=float(r["nbody_om"]),
                         w=float(r["nbody_w"]), tp=float(r["T_nbody_jd"]), M1=M1)
                Tn = float(r["T_nbody_jd"]); src = "N-body"
            else:
                c = dict(name=r["name"], q=float(e["q"]), e=float(e["e"]), i=float(e["i"]), om=float(e["om"]),
                         w=float(e["w"]), tp=float(r["T_kepler_jd"]), M1=M1)
                Tn = float(r["T_kepler_jd"]); src = "Kepler (N-body not found)"
            return c, r, Tn, src
    raise KeyError((name, n))


def run(key, name, n, obs, lo=None, hi=None, step=0.5, note=""):
    c, r, Tn, src = comet(name, n)
    lo = lo or r["win_3sig_lo"]; hi = hi or r["win_3sig_hi"]
    s1 = max((astro.parse_date(r["win_1sig_hi"]) - astro.parse_date(r["win_1sig_lo"])) / 2, 365.25)
    print(f"\n=== {key}: {r['name']} n={n}  T({src}) {astro.fmt_jd(Tn)}  1sig {r['win_1sig_lo']}..{r['win_1sig_hi']}"
          f"  3sig {r['win_3sig_lo']}..{r['win_3sig_hi']}  M1 {c['M1']}  scan {lo}..{hi}")
    if note:
        print("   note:", note)
    span = astro.parse_date(hi) - astro.parse_date(lo)
    for k in range(len(obs), max(len(obs) - 2, 0), -1):
        res = scan(c, obs, lo, hi, step=step, min_ok=k)
        print(f"  min_ok={k}/{len(obs)}: n_sol {res['n_solutions']}  T-fraction {res['frac_T_ok']:.2e} "
              f"(= {res['frac_T_ok'] * span:.1f} d of {span / 365.25:.0f} yr)")
        if not res["solutions"]:
            continue
        for s in res["solutions"][:3]:
            z = abs(s["T_best"] - Tn) / s1
            print(f"   T {s['T_start_str'][:13]}..{s['T_end_str'][:13]} best {s['T_best_str'][:13]} z {z:.2f} "
                  f"n_ok {s['n_ok']} failed {s['failed']} sep {s['total_sep']:.1f}")
        s = res["solutions"][0]
        for o, ob in zip(s["obs"], obs):
            g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], np.array([s["T_best"]]),
                                     float(astro.ut_to_tt(ob.jd_ut())))
            malt = dark_max_alt(float(g["ra_date"][0]), float(g["dec_date"][0]), g["sun_ra_date"], g["sun_dec_date"], ob.lat)
            print(f"     {o['label'][:60]:60s} RA {o['ra_date']:6.1f} Dec {o['dec_date']:+5.1f} {o['mansion'][0]}{o['mansion'][1]:.0f} "
                  f"m {o['mag']:4.1f} el {o['elong']:4.0f} D {o['delta']:.2f} r {o['r']:.2f} sep {o['sep']:4.1f} darkalt {malt:5.1f}")
        break


EVENTS = {}


def ev(f):
    EVENTS[f.__name__] = f
    return f


@ev
def de_cheseaux_1402():
    run("de_cheseaux_1402 (C/1402 D1; Meyer & Kronk 2025 propose T 1402-03-25)", "C/1743 X1", 1, [
        O("1402-01-17", **KYO, sky="dusk_west", mag_limit=4.5, label="korea-japan-192 Kyoto 01-17 W evening"),
        O("1402-02-20", **SEO, mansion="奎", ra_slop=10, mag_limit=4, label="korea-japan-193 Seoul 02-20 E of Kui, rays E"),
        O("1402-03-08", **CAI, mag_limit=-2.5, date_tol_days=4, label="arabic-026 Cairo early Sha'ban daylight (m<-2.5)"),
        O("1402-03-10", **MOS, sky="dusk_west", mag_limit=3, date_tol_days=6, label="rus-slavic-026 March evening, ~12 d"),
        O("1402-03-15", **SEO, mag_limit=4.0, label="korea-japan-194/195 still seen to 03-19"),
    ])


@ev
def de_cheseaux_1032():
    run("de_cheseaux_1032 (Meyer & Kronk 2025 propose 1032)", "C/1743 X1", 2, [
        O("1032-07-15", **KAI, sky="dawn_east", mag_limit=3, label="cn-song-033 07-15 NE near horizon haze, tail"),
        O("1032-07-27", **KAI, mag_limit=5, label="cn-song-033 vanished 07-27 (13 d)"),
    ])
    run("de_cheseaux_1034 (alternative: Song/Goryeo 1034-09-20 Zhang-Yi)", "C/1743 X1", 2, [
        O("1034-09-20", **KAI, mansion="張", ra_slop=12, label="cn-song-036 09-20 Zhang-Yi"),
        O("1034-09-21", **GYE, mansion="翼", ra_slop=12, label="korea-japan-072 09-21 from Zhen toward Yi/Zhang"),
    ])


@ev
def de_cheseaux_676():
    run("de_cheseaux_676 (C/676 P1; Meyer & Kronk 2025 propose T 676-11-04?)", "C/1743 X1", 3, [
        O("0676-08-15", **ROM, sky="dawn_east", mag_limit=3.5, date_tol_days=15, label="west-065 Aug 676 east, very bright"),
        O("0676-09-04", **CHA, mansion="井", label="cn-tang-013 09-04 at Dongjing pointing to Beihe"),
        O("0676-08-25", **GYE, asterism="北河", asterism_slop=8, date_tol_days=15, label="korea-japan-044 Aug: between Beihe and Jishui"),
        O("0676-10-01", **CHA, asterism="文昌", asterism_slop=12, date_tol_days=12, label="cn-tang-013 moved NE, swept Zhongtai toward Wenchang"),
        O("0676-10-30", **CHA, mag_limit=5.5, label="cn-tang-013 last seen ~10-31 (58 d)"),
    ])


@ev
def de_cheseaux_336():
    run("de_cheseaux_336 (Meyer & Kronk 2025 propose 336)", "C/1743 X1", 4, [
        O("0336-02-16", **JIAN, mansion="奎", sky="dusk_west", label="cn-medieval-051 336-02-16 evening W in Kui"),
    ])


@ev
def great1807_149():
    run("great1807_149", "C/1807 R1", 1, [
        O("0149-10-19", **LUO, asterism="天市", asterism_slop=4, label="cn-early-104 149-10-19 in Tianshi, tail to SE"),
        O("0149-10-22", **LUO, mag_limit=5.5, label="cn-early-104 gone 10-22 (may be weather)"),
    ])


@ev
def messier1769_bc():
    run("messier1769_-237 (Shiji: W then N, from Dou southward 80 d)", "C/1769 P1", 1, [
        O("-0237-05-15", **XIA, sky="dusk_west", mag_limit=4, date_tol_days=30, label="cn-early-023 seen in W"),
        O("-0237-06-15", **XIA, mansion="斗", ra_slop=15, mag_limit=4, date_tol_days=30, label="cn-early-023 near Dou"),
        O("-0237-07-25", **XIA, mag_limit=5, date_tol_days=20, label="cn-early-023 80 d"),
    ])
    run("messier1769_-203 (bo at Dajiao ~10 d)", "C/1769 P1", 1, [
        O("-0203-08-28", **XIA, asterism="大角", asterism_slop=5, date_tol_days=15, label="cn-early-025 bo at Dajiao"),
        O("-0203-09-08", **XIA, mag_limit=5.5, date_tol_days=15, label="cn-early-025 set after ~10 d"),
    ])
    run("messier1769_-156 (bo in W, base Wei-Ji, tail to Xu-Wei, 16 d)", "C/1769 P1", 1, [
        O("-0156-10-17", **XIA, mansion="箕", ra_slop=12, sky="dusk_west", date_tol_days=14, label="cn-early-028 W, base at Wei/Ji"),
        O("-0156-11-02", **XIA, mag_limit=5.5, date_tol_days=14, label="cn-early-028 16 d"),
    ])


@ev
def ryves_8th_c():
    for key, obs in [
        ("730 (Wuche 06-30, Bi-Mao 07-09)", [O("0730-06-30", **CHA, asterism="五車", asterism_slop=5, label="cn-tang-027"),
                                             O("0730-07-09", **CHA, mansion="畢", ra_slop=10, label="cn-tang-028")]),
        ("738 (Ziwei, Dipper bowl 04-01)", [O("0738-04-01", **CHA, asterism="北斗", asterism_slop=8, label="cn-tang-029")]),
        ("767 (Paogua 01-22, 20 d)", [O("0767-01-22", **CHA, asterism="匏瓜", asterism_slop=5, label="cn-tang-034"),
                                      O("0767-02-10", **CHA, mag_limit=5.5, label="cn-tang-034 end")]),
        ("770 (Wuche 05-26 -> N -> Sangong 07-15, 60 d)", [O("0770-05-26", **CHA, asterism="五車", asterism_slop=5, label="cn-tang-035 Wuche"),
                                                           O("0770-06-15", **CHA, dec_range=(50, 90), label="cn-tang-035 06-15 in the north"),
                                                           O("0770-07-24", **CHA, mag_limit=5.5, label="cn-tang-035 gone 07-25")]),
        ("773 (below Shen 01-17)", [O("0773-01-17", **CHA, mansion="參", ra_slop=8, dec_range=(-40, 5), label="cn-tang-036")]),
    ]:
        run("ryves " + key, "C/1931 P1", 1, obs, lo="0715-01-01", hi="0805-12-31", step=1.0)


@ev
def ikeyaseki_943():
    run("ikeya-seki B n=1 vs 943-11-05 (Jiao)", "C/1965 S1-B", 1, [
        O("0943-11-05", lat=34.8, lon=114.3, sky="dawn_east", mansion="角", label="cn-tang-096 943-11-05 at Jiao"),
    ])


if __name__ == "__main__":
    keys = sys.argv[1:] or list(EVENTS)
    for k in keys:
        EVENTS[k]()
