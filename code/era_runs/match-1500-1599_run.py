"""Match 1500-1599 AD records to orbits (agent match-1500-1599). Run from anywhere:
   python3 match-1500-1599_run.py [--refine]
Writes ../match-1500-1599.csv and ../match-1500-1599_scan.txt"""
import csv, glob, math, os, sys, time, json
import numpy as np
BASE = "/mnt/project-files/comets"
sys.path.insert(0, BASE + "/orbits/code")
os.chdir(BASE + "/orbits/code")
import astro, match
from match import Observation as O, scan

SLUG = "match-1500-1599"
OUT = BASE + "/matches/"

# ---------- records in era
recs = {}
for f in sorted(glob.glob(BASE + "/records/*.csv") + glob.glob(BASE + "/records2/*.csv")):
    if "literature" in f or "xref_recheck" in f: continue   # xref_recheck.csv repeats ids with other columns
    for r in csv.DictReader(open(f, encoding="utf-8")):
        d = r.get("date_julian") or ""
        y = d.split("-")[0].split("/")[0]
        if y.isdigit() and 1500 <= int(y) <= 1599:
            recs[r["id"]] = r

BJ = dict(lat=39.9, lon=116.4)   # Beijing (Ming)
SE = dict(lat=37.6, lon=127.0)   # Seoul (Joseon)
def B(*a, **k): return O(*a, **{**BJ, **k})
def K(*a, **k): return O(*a, **{**SE, **k})
def dec_npd(npd_du, tol=4):  # 去極度 (du) -> dec range
    d = 90 - npd_du * 360 / 365.25
    return (d - tol, d + tol)

# ---------- events: (event_id, record-id spec, observations, literature id, note)
def ids(prefix, a, b): return [f"{prefix}-{i:03d}" for i in range(a, b + 1)]
EV = [
 ("E1500", ["cn-ming-069"] + ids("korea-japan", 258, 261) + ["persian-ottoman-other-017"],
  [B("1500-05-08", mansion="壁", du=0, du_tol=8, dec_range=(-25, 15), date_tol_days=2, label="cn 05-08 above Leibizhen, between Shi/Bi"),
   K("1500-05-18", mansion="室", label="kj 05-18 Shi"),
   K("1500-06-17", asterism="紫微", mag_limit=6, label="kj 06-17 Ziwei/Nushi")],
  "C/1500 H1 (proposed = C/1861 J1, Branham 2014)", ""),
 ("E1502", ["cn-ming-070"],
  [B("1502-11-28", mansion="張", label="11-28 Zhang"), B("1502-12-03", mansion="翼", date_tol_days=4, date_step=2, label="~12-03 Yi")],
  "", "moving guest star"),
 ("E1506", ["cn-ming-071", "korea-japan-262", "korea-japan-263"],
  [K("1506-07-29", asterism="紫微", label="kj 07-29 Ziwei"), B("1506-07-31", asterism="紫微", label="cn 07-31 W wall Ziwei"),
   K("1506-08-07", asterism="紫微", label="kj 08-07 Ziwei")],
  "C/1506 O1", ""),
 ("E1509MX", ["mesoamerica-002", "mesoamerica-003", "mesoamerica-004", "mesoamerica-005", "mesoamerica-007"],
  [O("1510-01-01", lat=19.4, lon=-99.1, date_tol_days=360, date_step=5, label="1509-1510 (year) eastern light, Mexico")], "",
  "Aztec omen; year precision; zodiacal light/volcano suggested; no position"),
 ("E1517MX", ["mesoamerica-006"], [O("1517-07-01", lat=19.4, lon=-99.1, date_tol_days=180, date_step=5, label="1517 daylight falling 'comet'")], "",
  "daylight fragmenting fireball (bolide), not a comet"),
 ("E1520", ["cn-ming-072", "rus-slavic-036"], [B("1520-02-04", date_tol_days=14, date_step=2, label="1520 1st month, no position")], "", "no position"),
 ("E1521", ["cn-ming-073"], [B("1521-02-07", label="02-07 SE")], "", "likely meteor train (record notes)"),
 ("E1523", ["cn-ming-074"], [B("1523-07-27", asterism="天市", date_tol_days=14, date_step=2, label="1523 6th month Tianshi")], "", ""),
 ("E1529a", ["cn-ming-075"], [B("1529-01-25", label="01-25 long star")], "", "changxing; cf. X/1529 C1 Kreutz suspect"),
 ("E1529b", ["cn-ming-076"], [B("1529-08-18", date_tol_days=14, date_step=2, label="1529 7th month")], "", "changxing repeat, no details"),
 ("E1531", ["cn-ming-077"] + ids("korea-japan", 264, 271) + ["india-tibet-002", "mesoamerica-011", "rus-slavic-037"],
  [B("1531-08-05", mansion="井", label="cn 08-05 Jing"), K("1531-08-15", asterism="太微", label="kj 08-15 Taiwei"),
   K("1531-08-16", mansion="翼", label="kj 08-16 Yi")],
  "1P/Halley (established)", ""),
 ("E1532a", ["cn-ming-078"], [B("1532-03-09", label="03-09 SE guest star w/ rays"), B("1532-03-27", label="03-27 last")], "", ""),
 ("E1532b", ["cn-ming-079"] + ids("korea-japan", 272, 277) + ["rus-slavic-038", "vietnam-043"],
  [B("1532-09-02", mansion="井", label="cn 09-02 Jing"), K("1532-09-14", mansion="柳", label="kj 09-14 below Liu"),
   K("1532-12-30", asterism="天市", mag_limit=6, label="kj 12-30 Tianshi W wall")],
  "C/1532 R1", ""),
 ("E1533", ["cn-ming-080"] + ids("korea-japan", 278, 292) + ["india-tibet-003", "mesoamerica-012", "rus-slavic-039", "rus-slavic-040"],
  [K("1533-07-04", mansion="參", du=1, asterism="五車", label="kj 07-04 Shen1/Wuche"), K("1533-07-13", asterism="天船", label="kj 07-13 Tianchuan"),
   K("1533-07-29", asterism="王良", label="kj 07-29 Wangliang"), K("1533-08-09", asterism="天津", mag_limit=6, label="kj 08-09 Tianjin")],
  "C/1533 M1", ""),
 ("E1534", ["cn-ming-081", "mesoamerica-013"], [B("1534-06-12", asterism="騰蛇", label="06-12 Tengshe"), B("1534-06-28", asterism="閣道", date_tol_days=8, date_step=2, label="later Gedao")], "", ""),
 ("E1535MX", ["mesoamerica-014"], [O("1535-07-01", lat=19.4, lon=-99.1, date_tol_days=180, date_step=5, label="1535 'star smoked'")], "",
  "probably Citlaltepetl volcanic activity"),
 ("E1537MX", ["mesoamerica-015"], [O("1537-07-01", lat=19.4, lon=-99.1, date_tol_days=210, date_step=5, label="1537 'star smoked'")], "",
  "possibly C/1538 A1 (Jan 1538) if year boundary loose, or volcano"),
 ("E1536", ["cn-ming-082"], [B("1536-03-24", asterism="天棓", label="03-24 Tianbang")], "", ""),
 ("E1538", ids("korea-japan", 293, 296), [K("1538-01-19", sky="dusk_west", label="01-19 WSW"), K("1538-01-29", sky="dusk_west", label="01-29 W")], "C/1538 A1", ""),
 ("E1539", ["cn-ming-083"] + ids("korea-japan", 297, 308) + ["mesoamerica-016"],
  [K("1539-04-20", asterism="三台", label="kj 04-20 Santai"), K("1539-04-23", asterism="軒轅", label="kj 04-23 Xuanyuan"),
   K("1539-05-22", asterism="酒旗", label="kj 05-22 Jiuqi"), K("1539-05-26", mansion="星", mag_limit=6, label="kj 05-26 Xing")],
  "C/1539 H1", ""),
 ("E1545", ["cn-ming-084"], [B("1545-12-26", asterism="天棓", label="12-26 Tianbang"), B("1546-01-05", mansion="箕", date_tol_days=8, date_step=2, label="later Ji")], "", ""),
 ("E1554", ["cn-ming-085"] + ids("korea-japan", 309, 312),
  [K("1554-06-26", asterism="魁", label="kj 06-26 Dipper bowl"), K("1554-06-30", asterism="文昌", mansion="張", du=2, du_tol=3, label="kj 06-30 Wenchang/Zhang2")],
  "C/1554 L1", ""),
 ("E1556", ["cn-ming-086"] + ids("korea-japan", 313, 328) + ["rus-slavic-041", "rus-slavic-042", "rus-slavic-043"],
  [K("1556-03-07", mansion="軫", du=14, dec_range=dec_npd(79), label="kj 03-07 Zhen14 NPD79"),
   K("1556-03-09", mansion="角", du=0, dec_range=dec_npd(65), label="kj 03-09 Jiao0 NPD65"),
   K("1556-03-12", mansion="亢", du=8, dec_range=dec_npd(32), label="kj 03-12 Kang8 NPD32"),
   K("1556-04-07", mansion="壁", dec_range=dec_npd(60), mag_limit=6, label="kj 04-07 Bi NPD60")],
  "C/1556 D1", ""),
 ("E1557", ["cn-ming-087"] + ids("korea-japan", 329, 335),
  [K("1557-10-13", asterism="天市", label="kj 10-13 Tianshi"), K("1557-10-22", mansion="斗", label="kj 10-22 Dou"), K("1557-10-26", mansion="斗", label="kj 10-26 Dou")],
  "C/1557 T1", ""),
 ("E1558", ids("korea-japan", 336, 345),
  [K("1558-08-08", asterism="太微", label="kj 08-08 Taiwei"), K("1558-09-02", asterism="貫索", label="kj 09-02 N of Tianshi/Guansuo"),
   K("1558-09-11", asterism="天市", mag_limit=6, label="kj 09-11 Tianshi")],
  "C/1558 P1", ""),
 ("E1567", ["korea-japan-346"], [K("1567-01-10", label="01-10 S long star")], "", ""),
 ("E1569", ["cn-ming-088"], [B("1569-11-09", asterism="天市", label="11-09 Tianshi")], "", "Kronk: comet of 1569 Nov (C/1569 X?)"),
 ("E1570", ["persian-ottoman-other-002"], [O("1570-07-01", lat=33, lon=50, date_tol_days=180, date_step=5, label="1570 (year), west")], "", "year precision only"),
 ("E1576", ["korea-japan-347"], [K("1576-09-02", label="09-02 no position")], "", ""),
 ("E1577", ["cn-ming-089"] + ["korea-japan-348"] + ids("india-tibet", 4, 7) + ["persian-ottoman-other-001", "persian-ottoman-other-018", "vietnam-044", "vietnam-045"],
  [B("1577-11-14", mansion="箕", sky="dusk", date_tol_days=2, label="cn 11-14 Wei/Ji dusk SW"), B("1577-11-30", mansion="牛", mag_limit=6, date_tol_days=8, date_step=2, label="cn later Dou/Niu")],
  "C/1577 V1", ""),
 ("E1578", ["cn-ming-090"], [B("1578-02-22", sky="dusk_west", label="02-22 west")], "", "probably bolide"),
 ("E1579", ["korea-japan-349"], [K("1579-10-05", mansion="尾", ra_slop=10, date_tol_days=14, date_step=2, label="1579 lunar m9 (=09-21..10-19 per date_fixes) between Ji and Wei")], "", ""),
 ("E1580", ["cn-ming-091", "korea-japan-350", "rus-slavic-044", "vietnam-046"], [B("1580-10-01", label="10-01 SE"), B("1580-11-20", mag_limit=6, label="~70 d later")], "C/1580 T1", ""),
 ("E1582", ["cn-ming-092"], [B("1582-05-20", sky="dusk_west", asterism="五車", asterism_slop=15, label="05-20 NW tail to Wuche")], "C/1582 J1", ""),
 ("E1584", ["cn-ming-093"], [B("1584-07-11", mansion="房", label="07-11 Fang")], "", "guest star in Fang; no motion"),
 ("E1584MX", ["rus-slavic-045"], [O("1584-01-15", lat=55.75, lon=37.6, date_tol_days=45, date_step=3, label="winter 1583/84 tailed star over Moscow")], "",
  "Russian; season precision; no position"),
 ("E1585", ["cn-ming-094"] + ids("korea-japan", 351, 353),
  [B("1585-10-13", asterism="羽林", label="cn 10-13 Yulin"), K("1585-10-20", mansion="壁", du=7, dec_range=dec_npd(101.5), label="kj 10-20 Bi7 NPD101.5"),
   K("1585-11-15", mansion="胃", mag_limit=6, label="kj 11-15 Wei(stomach)")],
  "C/1585 T1", ""),
 ("E1591", ["cn-ming-095", "vietnam-047"], [B("1591-04-13", sky="dusk_west", label="04-13 NW"), B("1591-04-23", mansion="婁", label="04-23 Lou")], "", "Kronk: C/1591 F1 (Tycho)"),
 ("E1593", ["cn-ming-096"] + ["korea-japan-358", "korea-japan-359", "korea-japan-360", "korea-japan-361", "korea-japan-362", "korea-japan-364", "vietnam-048"],
  [B("1593-07-30", mansion="井", label="cn 07-30 Jing"), K("1593-08-06", asterism="紫微", label="kj 08-06 W wall Ziwei"),
   K("1593-08-25", asterism="華蓋", mag_limit=6, label="kj 08-25 Huagai/Chuanshe")],
  "C/1593 O1", ""),
 ("E1596", ["cn-ming-097"] + ids("korea-japan", 367, 373) + ["vietnam-049"],
  [K("1596-07-25", asterism="三台", label="kj 07-25 Santai"), K("1596-07-30", asterism="少微", label="kj 07-30 Shaowei"),
   K("1596-08-19", asterism="郎位", mag_limit=6, label="kj 08-19 Langwei")],
  "C/1596 N1", ""),
]
VN = dict(lat=21.03, lon=105.85)
EV += [
 ("E1503VN", ["vietnam-039"], [O("1503-05-10", sky="dawn_east", date_tol_days=14, date_step=2, label="1503 lunar m4 east", **VN)], "", "Vietnamese only; direction only"),
 ("E1504VN", ["vietnam-040"], [O("1504-09-22", date_tol_days=14, date_step=2, label="1504 lunar m8 NW long star", **VN)], "", "Vietnamese only; direction only"),
 ("E1509VN", ["vietnam-041", "vietnam-042"], [O("1509-11-12", sky="dusk_west", label="11-12 white hui W, 10 d", **VN),
   O("1509-12-26", date_tol_days=14, date_step=2, mag_limit=6, label="lunar m11 white vapour SE 10 zhang", **VN)], "", "Vietnamese only; direction only; 042 may be a separate phenomenon"),
]
EXCLUDED = {("X1572", ("persian-ottoman-other-023",)): "SN 1572 (Tycho's supernova), not a comet",
("X1592", tuple(["korea-japan-354", "korea-japan-355", "korea-japan-356", "korea-japan-357", "korea-japan-363", "korea-japan-365", "korea-japan-366"])):
            "stationary guest stars 1592-93 (Cetus=Mira?/Cas/...) visible >1 yr: novae/variables, excluded"}

assigned = [i for e in EV for i in e[1]] + [i for k in EXCLUDED for i in k[1]]
missing = sorted(set(recs) - set(assigned)); extra = sorted(set(assigned) - set(recs))
dups = sorted({i for i in assigned if assigned.count(i) > 1})

# ---------- candidate orbits
def yfrac(s):
    s = s.lstrip("+"); return astro.parse_date(s)
cands = []
for r in csv.DictReader(open(BASE + "/orbits/predicted_returns.csv")):
    if not r["win_3sig_lo"] or "before" in r["T_nbody"] or not r["nbody_P_osc_y"]: continue
    lo, hi = yfrac(r["win_3sig_lo"]), yfrac(r["win_3sig_hi"])
    if r["name"][:2] in ("1P", "12", "55", "10"): continue
    P = float(r["nbody_P_osc_y"]); q = float(r["nbody_q"])
    e = 1 - q / P ** (2 / 3)
    c = dict(name=r["name"], q=q, e=e, i=float(r["nbody_i"]), om=float(r["nbody_om"]), w=float(r["nbody_w"]),
             tp=float(r["T_nbody_jd"]), per_y=P, M1=float(r["M1"] or 6))
    cands.append(dict(c=c, n=int(r["n_back"]), lo=lo, hi=hi, Tn=float(r["T_nbody_jd"]), naked=r["naked_eye"]))

# periodic: N-body orientation per return (cached)
PER_CACHE = OUT + "code/match-1500-1599_periodic.json"
per_specs = [("1P/Halley", "1531-08-25"), ("12P/Pons-Brooks", "1528-06-01"), ("12P/Pons-Brooks", "1599-06-01"),
             ("55P/Tempel-Tuttle", "1533-03-01"), ("55P/Tempel-Tuttle", "1566-03-01"), ("55P/Tempel-Tuttle", "1599-03-01"),
             ("109P/Swift-Tuttle", "1479-06-01"), ("109P/Swift-Tuttle", "1610-02-01")]
if os.path.exists(PER_CACHE):
    pc = json.load(open(PER_CACHE))
else:
    pc = {}
    for nm, Ta in per_specs:
        t0 = time.time(); c = match.comet_for_return(match.load_comet(nm), Ta)
        pc[nm + "@" + Ta] = c; print("nbody", nm, Ta, astro.fmt_jd(c.get("T_nbody", 0), True), f"{time.time()-t0:.0f}s", flush=True)
    json.dump(pc, open(PER_CACHE, "w"))
for k, c in pc.items():
    Tn = c.get("T_nbody", c["tp"])
    if k.startswith("1P"):   # Halley 1531 T is fixed by its own apparition: lit. 1531-08-25 (N-body w/o non-grav gives 07-09)
        Tc = astro.parse_date("1531-08-25"); lo_, hi_ = Tc - 60, Tc + 60
    else:
        lo_, hi_ = Tn - 365, Tn + 365
    cands.append(dict(c=c, n=0, lo=lo_, hi=hi_, Tn=Tn, naked="periodic", key=k))

# ---------- scan
refine = "--refine" in sys.argv
rows, log = [], []
t_start = time.time()
for ev_id, rids, obs, lit, note in EV:
    jds = [o.jd_ut() for o in obs]
    e_lo, e_hi = min(jds) - 365, max(jds) + 365
    npos = sum(1 for o in obs if (o.mansion or o.asterism or o.ra_range or o.dec_range))
    minok = len(obs) if len(obs) <= 2 else max(2, math.ceil(0.6 * len(obs)))
    hits = []
    emid = 0.5 * (min(jds) + max(jds)); chosen = {}
    for cd in cands:
        if max(cd["lo"], e_lo) >= min(cd["hi"], e_hi): continue
        key = cd["c"]["name"] + str(cd.get("key", ""))
        if key not in chosen or abs(cd["Tn"] - emid) < abs(chosen[key]["Tn"] - emid): chosen[key] = cd
    for cd in chosen.values():
        lo, hi = max(cd["lo"], e_lo), min(cd["hi"], e_hi)
        res = scan(cd["c"], obs, lo, hi, step=2.0, min_ok=minok)
        if not res["solutions"]: continue
        if refine:
            sols = []
            for s in res["solutions"]:
                r2 = scan(cd["c"], obs, s["T_start"] - 3, s["T_end"] + 3, step=0.25, min_ok=minok)
                sols += r2["solutions"]
            if not sols: continue
            step = 0.25
        else:
            sols = res["solutions"]; step = 2.0
        best = min(sols, key=lambda s: (-s["n_ok"], s["total_sep"]))
        okdays = sum(s["T_end"] - s["T_start"] + step for s in sols)
        wf = okdays / (cd["hi"] - cd["lo"])
        peak = min(o["mag"] for o in best["obs"])
        ispos = [bool(o.mansion or o.asterism or o.ra_range or o.dec_range) for o in obs]
        npos_ok = sum(1 for o, ip in zip(obs, ispos) if ip and (o.label not in best["failed"]))
        hits.append(dict(cd=cd, best=best, sols=sols, wf=wf, okdays=okdays, peak=peak, npos_ok=npos_ok))
        log.append(f"{ev_id} {cd['c']['name']} n={cd['n']}: {len(sols)} intervals, {okdays:.1f} d ok, best T {best['T_best_str']} {best['n_ok']}/{len(obs)} sep {best['total_sep']:.1f} peak m {peak:.1f}")
    cultures = sorted({recs[i]["culture"] for i in rids if i in recs})
    dates = sorted(recs[i]["date_julian"] for i in rids if i in recs)
    base = dict(event_id=ev_id, record_ids=";".join(rids), date_first=dates[0], date_last=dates[-1], cultures=";".join(cultures),
                positions_used=" | ".join(o.label for o in obs), n_obs_total=len(obs))
    vis_only = [h for h in hits if h["npos_ok"] == 0]
    hits = [h for h in hits if h["npos_ok"] > 0]
    vis_note = ("visibility-only (no position) consistent with %d comets of the set: %s; not counted as fits. " %
                (len(vis_only), ",".join(sorted({h["cd"]["c"]["name"].split(" (")[0] for h in vis_only})))) if vis_only else ""
    if hits:
        for h in hits:
            c = h["cd"]["c"]; b = h["best"]
            rows.append({**base, "comet": c["name"], "return_n": h["cd"]["n"] if h["cd"]["n"] else h["cd"].get("key", ""),
                         "T_best": b["T_best_str"], "T_range_fit": ";".join(f"{s['T_start_str']}..{s['T_end_str']}" for s in h["sols"][:6]),
                         "n_obs_ok": b["n_ok"], "window_fraction": f"{h['wf']:.2e}", "peak_mag": f"{h['peak']:.1f}",
                         "classification": "", "literature_ref": lit,
                         "notes": f"npos={npos}; npos_ok={h['npos_ok']}; sep_sum={b['total_sep']:.1f}deg; naked_eye={h['cd']['naked']}; ok_days={h['okdays']:.1f}; failed={','.join(b['failed'])}; " + note,
                         "_npos_ok": h["npos_ok"], "_sep": b["total_sep"],
                         "_mags": [o["mag"] for o in b["obs"]]})
    else:
        rows.append({**base, "comet": "", "return_n": "", "T_best": "", "T_range_fit": "", "n_obs_ok": 0, "window_fraction": "",
                     "peak_mag": "", "classification": "UNMATCHED", "literature_ref": lit, "notes": f"npos={npos}; " + vis_note + note, "_mags": []})
    print(ev_id, len(hits), "hits", f"{time.time()-t_start:.0f}s", flush=True)

json.dump(dict(rows=rows, log=log, missing=missing, extra=extra, dups=dups, nrec=len(recs), runtime=time.time() - t_start),
          open(OUT + "code/match-1500-1599_raw%s.json" % ("_refined" if refine else ""), "w"), ensure_ascii=False, indent=0, default=str)
print("records", len(recs), "missing", missing, "extra", extra, "dups", dups)
print("\n".join(log))
