"""match-100bc-99: match comet records dated -99..99 (astronomical years) to the orbits set.
Follows /mnt/project-files/comets/matches/MATCH_SPEC.md.
Run: python3 match-100bc-99_run.py [--only E14,E30] [--out PATH]
"""
import sys, os, csv, json, math, time, re, argparse
OC = "/mnt/project-files/comets/orbits/code"
sys.path.insert(0, OC); os.chdir(OC)
import numpy as np
import astro, mansions, ephem
from match import Observation as O, scan, load_comet

HERE = "/mnt/project-files/comets/matches/"
SLUG = "match-100bc-99"
PASS = json.load(open(HERE + "code/" + SLUG + "_periodic_passages.json"))
PERIODIC = {"1P/Halley": 1.5, "109P/Swift-Tuttle": 1.5, "12P/Pons-Brooks": 3.0, "55P/Tempel-Tuttle": 3.0}  # +- yr around N-body T
MAG_LIMIT = 6.0          # soft brightness filter (catalogue M1; ancient M1 unknown)

CHANGAN = dict(lat=34.3, lon=108.9)   # Han capital Chang'an (Former Han)
LUOYANG = dict(lat=34.7, lon=112.4)   # Later Han capital (from AD 25)
GYEONGJU = dict(lat=35.8, lon=129.2)
ROME = dict(lat=41.9, lon=12.5)
BABYLON = dict(lat=32.5, lon=44.4)


def jd(s):
    return astro.parse_date(s)


def venus_radec_j2000(date):
    t = jd(date) + 0.5
    v = ephem.position("venus", [t])[0] - ephem.position("earthmoon", [t])[0]
    ra = math.degrees(math.atan2(v[1], v[0])) % 360
    dec = math.degrees(math.asin(v[2] / np.linalg.norm(v)))
    return ra, dec


def ra_union(m1, m2, date):
    j = jd(date)
    lo = mansions.mansion_ra_range(m1, j)[0]
    hi = mansions.mansion_ra_range(m2, j)[1]
    return (lo, hi)


def events():
    E = []

    def ev(eid, recs, cultures, first, last, obs, min_ok=None, lit=None, note="", key=None):
        # key: indices of observations that must be satisfied (exact-day anchor positions)
        if key is None:
            key = [0] if len(obs) > 1 and min_ok is not None and min_ok < len(obs) else []
        E.append(dict(id=eid, recs=recs, cultures=cultures, first=first, last=last, obs=obs,
                      min_ok=min_ok, lit=lit or {}, note=note, key=key))
    ven = venus_radec_j2000("-68-02-10")
    # ---------------- events (positions parsed from the record CSVs) ----------------
    ev("E01", "cn-early-052;west-017;west-018", "Chinese;Roman;Babylonian", "-86-08-10", "-86-09-25",
       [O("-86-08-25", sky="dawn_east", date_tol_days=15, date_step=2, label="cn052 E (dawn) 7th month", **CHANGAN),
        O("-86-09-15", sky="dusk_west", date_tol_days=15, date_step=2, label="Babylon month VI: in W (dusk)", **BABYLON)],
       min_ok=1, lit={"1P/Halley": "-86-08-06 Stephenson, Yau & Hunger 1985; Yeomans & Kiang 1981"})
    ev("E02", "cn-early-053", "Chinese", "-83-03-12", "-83-04-10",
       [O("-83-03-26", sky="dusk", dec_range=(0, 90), date_tol_days=15, date_step=2,
          label="bo in NW (dusk, dec>0)", **CHANGAN)])
    ev("E03", "cn-early-054", "Chinese", "-85-01-01", "-80-12-31",
       [O("-83-01-01", asterism="天市", sky="dusk_west", date_tol_days=1095, date_step=6,
          label="in W at Tianshi east gate (year -85..-80)", **CHANGAN),
        O("-83-01-20", asterism="河鼓", date_tol_days=1095, date_step=6, label="passed Hegu", **CHANGAN)],
       note="Shiyuan era (-85..-80), date floating +-3 yr; obs scanned independently (weak). Possibly = E02.")
    ev("E04", "cn-early-055", "Chinese", "-76-10-17", "-76-11-15",
       [O("-76-10-31", ra=195.0, dec=72.0, radius=12.0, frame="j2000", date_tol_days=15, date_step=2,
          label="Zigong between Doushu(a UMa) and pole", **CHANGAN)])
    ev("E05", "cn-early-056", "Chinese", "-75-05-12", "-75-06-09",
       [O("-75-05-26", mansion="婁", du=0, du_tol=5, date_tol_days=14, date_step=2, label="between Kui and Lou", **CHANGAN)],
       note="zhuxing 'does not move': possibly nova")
    ev("E06", "cn-early-057", "Chinese", "-68-01-27", "-68-02-24",
       [O("-68-02-10", ra=ven[0], dec=ven[1], radius=25.0, frame="j2000", sky="dusk_west", date_tol_days=14,
          date_step=2, label="W, ~2 zhang from Venus", **CHANGAN)])
    ev("E07", "cn-early-058;cn-early-059", "Chinese", "-68-07-23", "-68-08-27",
       [O("-68-07-23", mansion="角", sky="dusk", label="07-23 between horns of Jiao, evening", **CHANGAN),
        O("-68-08-20", asterism="貫索", asterism_slop=6, label="08-20 NE of Guansuo", **CHANGAN),
        O("-68-08-27", asterism="天市", label="08-27 entered Tianshi", **CHANGAN)],
       min_ok=2, key=[1], lit={"109P/Swift-Tuttle": "-68-08-27 Yau, Yeomans & Weissman 1994; Kronk 1999"})
    ev("E08", "cn-early-060", "Chinese", "-60-07-24", "-60-08-21",
       [O("-60-08-07", sky="dawn_east", date_tol_days=14, date_step=2, label="bo in E (dawn)", **CHANGAN)])
    ev("E09", "cn-early-061;korea-japan-001;west-019;west-020", "Chinese;Korean;Roman", "-48-04-14", "-48-06-10",
       [O("-48-04-28", asterism="王良", asterism_slop=10, date_tol_days=14, date_step=2, label="9 chi NE of Wangliang", **CHANGAN),
        O("-48-05-25", asterism="紫宮", date_tol_days=20, date_step=2, label="reached Zigong", **CHANGAN)],
       note="Roman year-only records (Pliny, Lucan: comet of the civil war 49/48 BC) attached, not used as positions")
    ev("E10", "cn-early-062", "Chinese", "-47-05-03", "-47-05-31",
       [O("-47-05-17", ra=278.0, dec=-25.0, radius=6.0, frame="j2000", date_tol_days=14, date_step=2,
          label="4 chi E of 2nd star of Nandou", **CHANGAN)], note="no motion: nova candidate")
    ev("E11", "cn-early-063", "Chinese", "-46-06-20", "-46-07-18",
       [O("-46-07-04", asterism="卷舌", asterism_slop=8, date_tol_days=14, date_step=2, label="5 chi E of Juanshe", **CHANGAN)])
    ev("E12", "cn-early-064;korea-japan-002;west-021;west-022;west-023;west-024;west-025;west-026;west-027",
       "Chinese;Korean;Roman", "-43-05-18", "-43-07-30",
       [O("-43-06-01", mansion="參", sky="dusk", date_tol_days=15, date_step=2, label="cn: NW, Shen division", **CHANGAN),
        O("-43-07-24", sky="dusk", dec_range=(20, 80), date_tol_days=4, label="Rome: under Ursa Major, N-NW evening", **ROME)],
       min_ok=1, key=[], lit={"C/-43 K1": "Caesar's comet (not in orbits set)"},
       note="Caesar's comet C/-43 K1 has no orbit in our set")
    ev("E13", "cn-early-065", "Chinese", "-31-02-06", "-31-03-07",
       [O("-31-02-21", mansion="室", date_tol_days=14, date_step=2, label="bo in Yingshi, 6-7 zhang", **CHANGAN)])
    ev("E14", "cn-early-066;west-029", "Chinese;Roman", "-11-08-26", "-11-10-20",
       [O("-11-08-26", mansion="井", sky="dawn_east", label="08-26 Dongjing, dawn E", **CHANGAN),
        O("-11-08-31", asterism="軒轅", date_tol_days=4, label="along Xuanyuan", **CHANGAN),
        O("-11-09-07", sky="dusk_west", date_tol_days=1, label="13th day: W at dusk", **CHANGAN),
        O("-11-09-22", asterism="攝提", asterism_slop=8, date_tol_days=14, date_step=2, label="past Dajiao/Sheti", **CHANGAN),
        O("-11-10-08", asterism="天市", date_tol_days=12, date_step=2, label="reached Tianshi", **CHANGAN)],
       min_ok=4, lit={"1P/Halley": "-11-10-10 Yeomans & Kiang 1981; Kronk 1999"})
    ev("E15", "cn-early-067", "Chinese", "-4-03-09", "-4-05-20",
       [O("-4-03-23", mansion="牛", date_tol_days=14, date_step=2, label="came out at Qianniu, >70 d", **CHANGAN)],
       note="'Star of Bethlehem' candidate; comet/nova debated")
    ev("E16", "cn-early-068;korea-japan-003", "Chinese;Korean", "-3-03-24", "-3-04-25",
       [O("-3-04-10", asterism="河鼓", asterism_slop=5, date_tol_days=16, date_step=2, label="bo at Hegu", **CHANGAN)],
       note="'Star of Bethlehem' candidate")
    ev("E17", "cn-early-069", "Chinese", "13-11-22", "13-12-21",
       [O("13-12-06", date_tol_days=15, date_step=2, label="broom star, no position, 20+ d", **CHANGAN)],
       note="no position: any bright comet fits; weak")
    ev("E18", "cn-early-070", "Chinese", "22-11-13", "22-12-12",
       [O("22-11-27", mansion="張", date_tol_days=15, date_step=2, label="bo at Zhang, moved SE 5 d", **CHANGAN)])
    ev("E19", "cn-early-072", "Chinese", "39-03-13", "39-04-30",
       [O("39-03-13", mansion="昴", label="03-13 at Mao", **LUOYANG),
        O("39-04-05", asterism="離宮", date_tol_days=12, date_step=2, label="into Yingshi, offended Ligong", **LUOYANG),
        O("39-04-30", mansion="壁", label="04-30 reached Dongbi, vanished", **LUOYANG)],
       min_ok=2)
    ev("E20", "korea-japan-004", "Korean", "46-11-22", "46-12-21",
       [O("46-12-07", dec_range=(-60, 5), date_tol_days=15, date_step=2, label="comet in S, 20 d", **GYEONGJU)],
       note="position only 'south': weak")
    ev("E21", "korea-japan-005", "Korean", "54-02-20", "54-03-20",
       [O("54-03-07", asterism="紫宮", date_tol_days=15, date_step=2, label="comet in Zigong", **GYEONGJU)])
    ev("E22", "cn-early-073;west-031;west-032;west-033;west-034", "Chinese;Roman", "54-06-09", "54-07-09",
       [O("54-06-09", mansion="井", du=20, du_tol=3, sky="dusk", label="06-09 Jing 20 du near Mercury", **LUOYANG),
        O("54-07-09", asterism="紫宮", date_tol_days=6, date_step=2, label="stopped at W wall of Zigong", **LUOYANG)],
       min_ok=2, note="Claudian comet of AD 54 (Seneca, Suetonius) attached, not used as positions")
    ev("E23", "cn-early-074", "Chinese", "55-12-06", "56-03-27",
       [O("55-12-06", mansion="星", label="12-06 among Qixing", **LUOYANG),
        O("56-03-27", mansion="鬼", ra_slop=6, label="03-27 vanished 6 chi NE of Yugui", **LUOYANG)],
       min_ok=2)
    ev("E24", "korea-japan-006", "Korean", "59-06-21", "59-07-20",
       [O("59-07-05", asterism="天船", date_tol_days=15, date_step=2, label="bo at Tianchuan", **GYEONGJU)],
       note="13 months before E25 (also Tianchuan): possibly same comet misdated by a year")
    ev("E25", "cn-early-075;west-035;west-036", "Chinese;Roman", "60-08-09", "60-09-12",
       [O("60-08-09", asterism="天船", asterism_slop=8, label="08-09 N of Tianchuan", **LUOYANG),
        O("60-09-12", mansion="亢", date_tol_days=3, label="S of Kang after 35 d", **LUOYANG)],
       min_ok=2, note="Roman comet of 60 (Seneca: 6 months, N->W->S; Tacitus) attached")
    ev("E26", "cn-early-076", "Chinese", "61-09-27", "61-12-05",
       [O("61-09-27", asterism="梗河", asterism_slop=4, label="came out at Genghe, 70 d", **LUOYANG)])
    ev("E27", "cn-early-077", "Chinese", "64-05-03", "64-07-16",
       [O("64-05-03", ra=185.0, dec=-3.0, radius=5.0, frame="j2000", label="S of Duanmen by Zuozhifa, 75 d", **LUOYANG)],
       note="no motion recorded: nova candidate")
    ev("E28", "west-037;west-038", "Roman", "64-11-15", "64-12-31",
       [O("64-12-10", date_tol_days=20, date_step=3, label="comet end of 64, rising several nights", **ROME)],
       note="no position")
    ev("E29", "cn-early-078", "Chinese", "65-07-29", "65-09-22",
       [O("65-07-29", ra_range=ra_union("柳", "張", "65-07-29"), label="07-29 at Liu-Zhang", **LUOYANG),
        O("65-08-10", asterism="軒轅", date_tol_days=10, date_step=2, label="offended Xuanyuan", **LUOYANG),
        O("65-08-25", asterism="太微", date_tol_days=15, date_step=2, label="encroached Taiwei", **LUOYANG),
        O("65-09-05", asterism="三台", date_tol_days=18, date_step=2, label="vapour to Upper Steps", **LUOYANG)],
       min_ok=3)
    ev("E30", "cn-early-079;cn-early-080;west-039", "Chinese;Judaean", "66-01-31", "66-04-10",
       [O("66-01-31", sky="dawn_east", label="01-31 in E", **LUOYANG),
        O("66-02-20", mansion="牛", label="02-20 at Qianniu", **LUOYANG),
        O("66-03-05", asterism="建", asterism_slop=6, date_tol_days=12, date_step=2, label="passed Jianxing", **LUOYANG),
        O("66-03-25", mansion="房", dec_range=(-60, -15), date_tol_days=15, date_step=2, label="reached S of Fang", **LUOYANG)],
       min_ok=3, key=[1], lit={"1P/Halley": "66-01-26 Yeomans & Kiang 1981; Kronk 1999"})
    ev("E31", "cn-early-081;cn-early-082", "Chinese", "70-12-22", "71-05-04",
       [O("71-01-05", asterism="軒轅", date_tol_days=14, date_step=2, label="came out at Xuanyuan (70 Dec-71 Jan)", **LUOYANG),
        O("71-03-06", mansion="昴", label="03-06 came out at Mao", **LUOYANG),
        O("71-05-04", asterism="軒轅", date_tol_days=3, label="vanished at right horn of Xuanyuan", **LUOYANG)],
       min_ok=2, key=[1])
    ev("E32", "cn-early-083", "Chinese", "75-07-14", "75-08-20",
       [O("75-07-14", mansion="張", label="07-14 at Zhang", **LUOYANG),
        O("75-07-28", ra=192.0, dec=27.0, radius=7.0, frame="j2000", date_tol_days=10, date_step=2, label="moved to Langjiang", **LUOYANG),
        O("75-08-05", asterism="太微", date_tol_days=12, date_step=2, label="S into Taiwei", **LUOYANG)],
       min_ok=2)
    ev("E33", "cn-early-084;west-040", "Chinese;Roman", "76-10-07", "76-11-15",
       [O("76-10-07", asterism="天市", label="10-07 came out in Tianshi", **LUOYANG),
        O("76-11-10", mansion="牛", du=3, date_tol_days=8, date_step=2, label="into Qianniu 3 du (40 d)", **LUOYANG)],
       min_ok=2, note="Pliny's acontias of Titus' 5th consulship (76) attached")
    ev("E34", "cn-early-085", "Chinese", "78-01-18", "78-05-03",
       [O("78-01-18", mansion="婁", du=3, label="01-18 at Lou 3 du", **LUOYANG),
        O("78-03-15", asterism="紫宮", date_tol_days=30, date_step=3, label="entered Zigong (106 d)", **LUOYANG)],
       min_ok=2)
    ev("E35", "korea-japan-007;west-041;west-042", "Korean;Roman", "79-03-20", "79-05-20",
       [O("79-04-01", sky="dawn_east", date_tol_days=15, date_step=2, label="seen in E", **GYEONGJU),
        O("79-04-15", dec_range=(35, 90), date_tol_days=15, date_step=2, label="then in N", **GYEONGJU)],
       min_ok=2, note="Vespasian's comet (died 79 Jun 23) attached")
    ev("E36", "cn-early-086;cn-early-087;korea-japan-008;korea-japan-009", "Chinese;Korean", "85-05-20", "85-06-30",
       [O("85-05-20", mansion="胃", du=8, sky="dawn_east", label="05-20 dawn E at Wei 8 du", **LUOYANG),
        O("85-06-05", asterism="閣道", date_tol_days=12, date_step=2, label="passed Gedao", **LUOYANG),
        O("85-06-20", asterism="紫宮", date_tol_days=18, date_step=2, label="entered Zigong (40 d)", **LUOYANG)],
       min_ok=3)
    return E


NOSCAN = [
    ("E37", "west-028", "Roman (Greek-language)", "-29", "-29", "year-only, no position (prodigies in Egypt 30 BC)"),
    ("E38", "west-030", "Roman", "9", "9", "year-only, poetic (Manilius: Varus disaster); no position"),
    ("E39", "cn-early-071", "Chinese", "30", "30", "anecdote (Yan Guang offending the Imperial Seat), date and nature doubtful; not scanned"),
]


def load_returns():
    rows = list(csv.DictReader(open("../predicted_returns.csv", encoding="utf-8")))
    out = []
    for r in rows:
        try:
            lo, hi = jd(r["win_3sig_lo"]), jd(r["win_3sig_hi"])
        except Exception:
            continue
        el = dict(name=r["name"], M1=float(r["M1"] or 6), tp=None)
        try:
            q = float(r["nbody_q"]); P = float(r["nbody_P_osc_y"])
            a = P ** (2 / 3); e = 1 - q / a
            el.update(q=q, e=e, i=float(r["nbody_i"]), om=float(r["nbody_om"]), w=float(r["nbody_w"]), orient="nbody")
        except Exception:
            c = load_comet(r["name"])
            el.update(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], orient="modern")
        out.append(dict(comet=el, n=int(r["n_back"]), lo=lo, hi=hi, T_nb=r["T_nbody"], naked=r["naked_eye"]))
    # periodic comets: one entry per N-body passage, orientation from that passage (= comet_for_return)
    for name, half in PERIODIC.items():
        base = load_comet(name)
        for k, p in enumerate(PASS[name]):
            el = dict(name=name, M1=base["M1"], q=p["q"], e=p["e"], i=p["i"], om=p["om"], w=p["w"], orient="nbody_passage")
            out.append(dict(comet=el, n=k + 1, lo=p["T"] - half * 365.25, hi=p["T"] + half * 365.25,
                            T_nb=p["T_str"], naked="periodic"))
    return out


def combined(res, key, min_ok):
    oks = np.array([p["ok"] for p in res["per_obs"]])
    m = oks.sum(axis=0) >= min_ok
    for k in key:
        m &= oks[k]
    return m


def merge_runs(T, mask):
    idx = np.flatnonzero(mask)
    if not len(idx):
        return []
    sp = np.flatnonzero(np.diff(idx) > 1)
    st = np.r_[idx[0], idx[sp + 1]]; en = np.r_[idx[sp], idx[-1]]
    return [(T[a], T[b]) for a, b in zip(st, en)]


def run_event(evd, returns, log):
    f, l = jd(evd["first"]), jd(evd["last"])
    span_lo, span_hi = f - 365.25, l + 365.25
    if evd["id"] == "E03":
        span_lo, span_hi = f - 365.25, l + 365.25
    obs = evd["obs"]
    for o in obs:
        o.mag_limit = MAG_LIMIT
    min_ok = evd["min_ok"] or len(obs)
    rows = []
    for R in returns:
        lo, hi = max(R["lo"], span_lo), min(R["hi"], span_hi)
        if hi <= lo:
            continue
        c = R["comet"]
        t0 = time.time()
        res = scan(c, obs, lo, hi, step=2.0, min_ok=min_ok)
        if not res["n_solutions"]:
            continue
        mask = combined(res, evd["key"], min_ok)
        if not mask.any():
            continue
        # refine hits at 0.25 d
        Tg = []
        for a, b in merge_runs(res["T"], mask):
            Tg.append(np.arange(max(lo, a - 4), min(hi, b + 4) + 0.125, 0.25))
        Tg = np.unique(np.concatenate(Tg))
        res2 = scan(c, obs, T_grid=Tg, min_ok=min_ok)
        mask2 = combined(res2, evd["key"], min_ok)
        if not mask2.any():
            continue
        runs = merge_runs(res2["T"], mask2)
        days = sum(b - a + 0.25 for a, b in runs)
        per = res2["per_obs"]
        oks = np.array([p_["ok"] for p_ in per]); seps = np.array([p_["sep"] for p_ in per])
        tot = np.sum(np.where(oks, seps, np.minimum(seps, 10.0) + 2.0), axis=0) - 2.0 * oks.sum(axis=0) * 0
        score = np.where(mask2, -oks.sum(axis=0) * 100 + tot, np.inf)
        k = int(np.argmin(score))
        best = dict(T_best=res2["T"][k], T_best_str=astro.fmt_jd(res2["T"][k], True), n_ok=int(oks[:, k].sum()),
                    total_sep=float(tot[k]),
                    failed=[o.label for o, p_ in zip(obs, per) if not p_["ok"][k]],
                    obs=[dict(label=o.label, ra_date=float(p_["ra_date"][k]), dec_date=float(p_["dec_date"][k]),
                              mag=float(p_["mag"][k]), elong=float(p_["elong"][k]), delta=float(p_["delta"][k]),
                              r=float(p_["r"][k]), sep=float(p_["sep"][k]),
                              mansion=mansions.mansion_of(float(p_["ra_date"][k]), float(p_["jd_used"][k])))
                         for o, p_ in zip(obs, per)])
        peak = min(o["mag"] for o in best["obs"])
        wf = days / (R["hi"] - R["lo"])
        frac_span = days / (hi - lo)
        # duration check at T_best: days within +-250 d of first obs with m<=MAG_LIMIT and elong>=15
        mm, vis = [], 0
        for t in np.arange(f - 150, l + 250, 2.0):
            g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], np.array([best["T_best"]]), float(t))
            mg = float(astro.comet_magnitude(c["M1"], g["r"], g["delta"], 4.0)[0]); mm.append(mg)
            vis += 2 * int(mg <= MAG_LIMIT and float(g["elong"][0]) >= 15)
        visdays = vis; mmin = float(min(mm))
        rows.append(dict(comet=c["name"], n=R["n"], T_best=best["T_best_str"],
                         T_range=" ; ".join(f"{astro.fmt_jd(a)}..{astro.fmt_jd(b)}" for a, b in runs[:6]) + (" ..." if len(runs) > 6 else ""),
                         n_ok=best["n_ok"], n_tot=len(obs), wf=wf, frac_span=frac_span, peak=peak, mmin=mmin,
                         visdays=visdays, failed=best["failed"], orient=c["orient"], naked=R["naked"],
                         obsdet=best["obs"], M1=c["M1"], total_sep=best["total_sep"]))
        log.write(f"  {evd['id']} {c['name']} n={R['n']}: fit T_best {best['T_best_str']} days {days:.1f} wf {wf:.2e} "
                  f"peak {peak:.1f} ({time.time()-t0:.1f}s)\n"); log.flush()
    return rows


def lit_for(evd):
    return evd["lit"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only"); ap.add_argument("--out", default=HERE + SLUG + ".csv")
    a = ap.parse_args()
    returns = load_returns()
    E = events()
    if a.only:
        E = [e for e in E if e["id"] in a.only.split(",")]
    log = open("/tmp/" + SLUG + "_scan.log", "a")
    out = []
    det = {}
    t00 = time.time()
    for evd in E:
        t0 = time.time()
        rows = run_event(evd, returns, log)
        pos = " | ".join(o.label for o in evd["obs"])
        lit = evd["lit"]
        fitted = {r["comet"] for r in rows}
        det[evd["id"]] = [{k: v for k, v in r.items()} for r in rows]
        base = dict(event_id=evd["id"], record_ids=evd["recs"], date_first=evd["first"], date_last=evd["last"],
                    cultures=evd["cultures"], positions_used=pos)
        rows.sort(key=lambda r: (-r["n_ok"], r["wf"]))
        for r in rows:
            if r["comet"] in lit:
                cls, ref = "KNOWN-CONFIRMED", lit[r["comet"]]
            else:
                cls, ref = "NEW-CANDIDATE", ""
            notes = (f"total_sep={r['total_sep']:.1f}deg; orient={r['orient']}; M1={r['M1']}; naked_eye={r['naked']}; frac_of_scanned_span={r['frac_span']:.3f}; "
                     f"min_m_near_event={r['mmin']:.1f}; days_m<={MAG_LIMIT}={r['visdays']}"
                     + (f"; failed: {', '.join(r['failed'])}" if r["failed"] else "")
                     + (f"; {evd['note']}" if evd["note"] else ""))
            out.append(dict(base, comet=r["comet"], return_n=r["n"], T_best=r["T_best"], T_range_fit=r["T_range"],
                            n_obs_ok=r["n_ok"], n_obs_total=r["n_tot"], window_fraction=f"{r['wf']:.3e}",
                            peak_mag=f"{r['peak']:.1f}", classification=cls, literature_ref=ref, notes=notes))
        for name, ref in lit.items():
            if name not in fitted:
                known_in_set = any(R["comet"]["name"] == name for R in returns)
                cls = "KNOWN-CONTRADICTED" if known_in_set else "UNMATCHED"
                out.append(dict(base, comet=name, return_n="", T_best="", T_range_fit="", n_obs_ok=0,
                                n_obs_total=len(evd["obs"]), window_fraction="", peak_mag="", classification=cls,
                                literature_ref=ref, notes=("literature comet scanned, no fit" if known_in_set else
                                                           "literature comet not in orbits set") + (f"; {evd['note']}" if evd["note"] else "")))
        if not rows:
            out.append(dict(base, comet="", return_n="", T_best="", T_range_fit="", n_obs_ok=0, n_obs_total=len(evd["obs"]),
                            window_fraction="", peak_mag="", classification="UNMATCHED", literature_ref="",
                            notes="no comet in orbits set fits" + (f"; {evd['note']}" if evd["note"] else "")))
        log.write(f"{evd['id']} done in {time.time()-t0:.0f}s, {len(rows)} fits\n"); log.flush()
    if not a.only:
        for eid, recs, cul, d1, d2, why in NOSCAN:
            out.append(dict(event_id=eid, record_ids=recs, date_first=d1, date_last=d2, cultures=cul, positions_used="",
                            comet="", return_n="", T_best="", T_range_fit="", n_obs_ok=0, n_obs_total=0, window_fraction="",
                            peak_mag="", classification="UNMATCHED", literature_ref="", notes=why))
    cols = "event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes".split(",")
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(out)
    json.dump(det, open(a.out.replace(".csv", "_detail.json"), "w"), indent=1, default=str)
    log.write(f"TOTAL {time.time()-t00:.0f}s\n")


if __name__ == "__main__":
    main()
