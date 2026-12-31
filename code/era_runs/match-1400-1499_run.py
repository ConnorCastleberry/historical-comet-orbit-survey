"""Record-to-orbit matching for records dated 1400-1499 AD (agent slug match-1400-1499).

Run from anywhere:  python3 match-1400-1499_run.py [EVENT_ID ...]
Writes ../match-1400-1499.csv (rows per event x fitting comet, or UNMATCHED) and
prints a log to stdout (captured into ../match-1400-1499_runlog.txt by the caller).

Method follows MATCH_SPEC.md:
 * events are hand-coded below from the records (positions interpreted by hand;
   J2000 circles used for asterisms that are not in mansions.py);
 * candidates = every LPC return in predicted_returns.csv whose N-body 3-sigma
   window overlaps [first-365 d, last+365 d], using the N-body osculating
   orientation of that return (nbody_q/i/om/w, e from nbody_P_osc_y) = the
   orientation comet_for_return() would give; plus 1P, 12P, 55P, 109P with
   comet_for_return() at the event date;
 * scan T over [first-400 d, last+400 d] intersected with the window, step 2 d,
   then refine at 0.25 d around every hit (+-6 d) and around the best near-miss.
"""
import csv, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.normpath(os.path.join(HERE, "..", "..", "orbits", "code"))
sys.path.insert(0, CODE)
import astro, mansions                                    # noqa: E402
from match import Observation, scan, load_comet, comet_for_return, evaluate_obs  # noqa: E402

PRED = os.path.join(CODE, "..", "predicted_returns.csv")
OUT = os.path.join(HERE, "..", "match-1400-1499.csv")
MAG_LIMIT = 5.5          # soft brightness filter (M1 unknown for most; default 6)

KOR = dict(lat=37.6, lon=127.0)     # Hanseong
NJ = dict(lat=32.05, lon=118.8)     # Nanjing (Ming capital to 1421)
BJ = dict(lat=39.9, lon=116.4)      # Beijing (from 1421)
JP = dict(lat=35.0, lon=135.8)      # Kyoto


def O(date, site, label, **kw):
    kw.setdefault("mag_limit", MAG_LIMIT)
    return Observation(date=date, label=label, **site, **kw)


def C(ra, dec, r):   # J2000 circle
    return dict(ra=ra, dec=dec, radius=r, frame="j2000")


def npd_dec(npd_du):
    return 90.0 - npd_du * 360.0 / 365.25


# ---------------------------------------------------------------- events
# each: id, records, cultures, obs (list), min_ok (None=all), lit (dict comet->ref),
#       note, positional (bool: has at least one position constraint), scan (bool)
EV = []


def ev(eid, recs, cultures, obs, min_ok=None, lit=None, note="", scan_it=True):
    EV.append(dict(id=eid, recs=recs, cultures=cultures, obs=obs, min_ok=min_ok,
                   lit=lit or {}, note=note, scan=scan_it))


ev("E1402", "korea-japan-192;korea-japan-193;korea-japan-194;korea-japan-195;india-tibet-013;persian-ottoman-other-016;persian-ottoman-other-017",
   "Korean;Japanese;Persian", [
       O("1402-01-17", JP, "Kyoto W evening 01-17 (date doubtful)", sky="dusk_west"),
       O("1402-02-20", KOR, "E of Kui 02-20", **C(30, 25, 12)),
       O("1402-03-19", KOR, "last seen 03-19 (visible)", mag_limit=6.5)],
   min_ok=2, lit={"C/1743 X1": "Meyer & Kronk 2025 (disputed; C/1743 X1 not in orbit set)"},
   note="C/1402 D1 great comet (daylight). Literature: possibly C/1743 X1 (judged unlikely); C/1743 X1 is not in elements.csv.")
ev("E1403", "korea-japan-196", "Korean", [O("1403-12-18", KOR, "NE 12-18 (assumed dawn)", sky="dawn_east")],
   note="Direction only; no asterism. Time of night assumed dawn (NE).")
ev("E1404a", "korea-japan-197", "Korean", [O("1404-03-01", KOR, "E (dawn) 03-01", sky="dawn_east")],
   note="Direction only.")
ev("E1404b", "cn-ming-033", "Chinese", [O("1404-11-14", NJ, "SE of Niandao 11-14", asterism="輦道", asterism_slop=6)],
   note="Stationary yellow star-like object: probably a nova (catalogued possible nova 1404). Tested anyway.")
ev("E1407", "cn-ming-034", "Chinese", [O("1407-12-15", NJ, "comet seen 12-15")], scan_it=False,
   note="No position: no orbit test possible.")
ev("E1417", "korea-japan-198", "Korean", [O("1417-03-18", KOR, "E (dawn) 03-18", sky="dawn_east")],
   note="Direction only.")
ev("E1424", "cn-ming-035", "Chinese", [], scan_it=False,
   note="Fireball/bolide (sound, ground lit) in Dou: not a comet; not tested.")
ev("E1430a", "cn-ming-036", "Chinese", [O("1430-09-09", NJ, "beside Nanhe 09-09", asterism="南河", asterism_slop=4)],
   note="Guest star, no motion, 26 d: nova or slow comet.")
ev("E1430b", "cn-ming-037", "Chinese", [
    O("1430-11-14", NJ, "S of Waiping 11-14", **C(15, 0, 9)),
    O("1430-11-21", NJ, "Tiancang/Tianyu 11-21", **C(28, -18, 14), date_tol_days=2)],
   note="pengxing moving SE from Psc into Cet; Waiping/Tianyu as J2000 circles.")
ev("E1431a", "cn-ming-038;cn-ming-039", "Chinese", [
    O("1431-01-04", NJ, "beside Jiuyou 01-04", asterism="九斿", asterism_slop=4),
    O("1431-04-29", NJ, "beside Jiuyou again 04-29", asterism="九斿", asterism_slop=4)],
   min_ok=1, note="Pellet-like star, 15 d, re-seen at the same place 4 months later: nova/variable-like. min_ok=1 (2 would need a 4-month-long stationary comet).")
ev("E1431b", "cn-ming-040;korea-japan-199", "Chinese", [O("1431-05-15", NJ, "bo in Dongjing 05-15", mansion="井")],
   note="korea-japan-199 is a Korean discussion of a Chinese report (含譽星), not an observation.")
ev("E1432", "cn-ming-041;cn-ming-042", "Chinese", [
    O("1432-02-03", NJ, "E dawn, tail sweeping Tianjin 02-03", sky="dawn_east", asterism="天津", asterism_slop=14),
    O("1432-02-29", NJ, "W evening 02-29 (17 d)", sky="dusk_west")],
   min_ok=1, note="Feb 3 dawn object + Feb 29 evening object; may be one comet after conjunction. Also tested as min_ok=2 (see notes).")
ev("E1433", "cn-ming-043;korea-japan-200;korea-japan-201;korea-japan-202;korea-japan-203;korea-japan-204;west-125;india-tibet-014;persian-ottoman-other-018;cn-ming-044",
   "Chinese;Korean;Egyptian(Arabic);Persian", [
       O("1433-09-15", NJ, "beside Tianqiang(天槍 for 天倉) 09-15", asterism="天槍", asterism_slop=6),
       O("1433-10-02", KOR, "Guansuo 10-02 (CN+KR)", asterism="貫索", asterism_slop=4),
       O("1433-10-07", KOR, "W wall Tianshi 10-07", **C(237, 10, 10)),
       O("1433-10-12", NJ, "Tianshi, swept Jin 10-12", asterism="天市", asterism_slop=2),
       O("1433-11-02", KOR, "W horizon 11-02", sky="dusk_west", mag_limit=6.5)],
   min_ok=4, note="C/1433 R1. 天倉 (Cetus) on 09-15 is inconsistent with Guansuo 17 d later; read as 天槍 (Bootes). cn-ming-044 (guixie in SE, 10-10) folded in, not used.")
ev("E1439a", "cn-ming-045;korea-japan-205;korea-japan-206;korea-japan-207;korea-japan-208;west-126", "Chinese;Korean;Egyptian(Arabic)", [
    O("1439-03-25", NJ, "beside Zhang 03-25", mansion="張"),
    O("1439-04-02", NJ, "swept Jiuqi 04-02", asterism="酒旗", asterism_slop=8),
    O("1439-04-06", NJ, "trespassed Gui ~04-06", mansion="鬼", date_tol_days=4, date_step=1),
    O("1439-04-12", KOR, "at Jing 04-12", mansion="井")],
   min_ok=3, note="Moving west Zhang->Jiuqi->Gui->Jing; evening near Cancer (Egypt).")
ev("E1439b", "cn-ming-046", "Chinese", [O("1439-07-12", NJ, "beside Bi, dawn (tail SW) 07-12", mansion="畢", sky="dawn_east")],
   note="55 d duration.")
ev("E1444", "cn-ming-047;korea-japan-209", "Chinese;Korean", [
    O("1444-08-06", BJ, "E wall Taiwei 08-06", **C(192, 6, 9)),
    O("1444-08-15", BJ, "entered Jiao, vanished 08-15", mansion="角", sky="dusk_west", mag_limit=6.5)],
   lit={}, note="C/1444 O1.")
ev("E1449", "cn-ming-048;cn-ming-049;korea-japan-210;korea-japan-211", "Chinese;Korean", [
    O("1449-12-20", BJ, "Shilou in Tianshi, Wei(尾) du 12-20", mansion="尾", **C(262, -8, 7)),
    O("1450-01-19", BJ, "outside Tianshi, swept Tianji 01-19", asterism="天紀", asterism_slop=5),
    O("1450-01-30", KOR, "last seen 01-30", mag_limit=6.5)],
   min_ok=2, note="C/1449 Y1 (Toscanelli).")
ev("E1452", "cn-ming-050", "Chinese", [O("1452-03-21", BJ, "bo in Bi(畢) 03-21", mansion="畢")])
ev("E1453", "cn-ming-051", "Chinese", [
    O("1453-01-04", BJ, "beside Jishiqi (M44) 01-04", asterism="鬼積尸", asterism_slop=4)],
   note="Slow westward guest star.")
ev("E1456", "cn-ming-052;korea-japan-212;korea-japan-213", "Chinese;Korean", [
    O("1456-05-27", BJ, "Wei(胃) NE dawn 05-27", mansion="胃", sky="dawn_east"),
    O("1456-06-22", BJ, "Liu(柳) NW evening, Xuanyuan 06-22", mansion="柳", sky="dusk_west"),
    O("1456-06-28", BJ, "Zhang 06-28", mansion="張"),
    O("1456-07-06", BJ, "entered Taiwei 07-06", asterism="太微", asterism_slop=3)],
   min_ok=3, lit={"1P/Halley": "Yeomans & Kiang 1981; Kronk 1999 (T 1456-06-09)"}, note="Calibration: Halley 1456.")
ev("E1457a", "cn-ming-053", "Chinese", [
    O("1457-01-14", BJ, "Bi(畢) 01-14", mansion="畢"),
    O("1457-01-23", BJ, "vanished 01-23 (visible)", mag_limit=6.5)],
   lit={"12P/Pons-Brooks": "Meyer, Kobayashi, Nakano & Green 2020 (T 1457-01-30)"}, note="Calibration: Pons-Brooks 1457 (C/1457 A1).")
ev("E1457a_wall", "cn-ming-053", "Chinese", [
    O("1457-01-14", BJ, "Bi(壁, emended from 畢) 01-14", mansion="壁"),
    O("1457-01-23", BJ, "vanished 01-23 (visible)", mag_limit=6.5)],
   lit={"12P/Pons-Brooks": "Meyer, Kobayashi, Nakano & Green 2020 (T 1457-01-30)"},
   note="Variant of E1457a with the homophone emendation 畢(Net, Tau) -> 壁(Wall, Peg/And); 'moving SE' fits 12P.")
ev("E1457b", "cn-ming-054;korea-japan-214;korea-japan-215", "Chinese;Korean", [
    O("1457-06-15", BJ, "Wei(危) dawn, tail SW 06-15", mansion="危", sky="dawn"),
    O("1457-06-22", BJ, "Shi(室) 06-22", mansion="室"),
    O("1457-07-16", KOR, "last Korean sighting 07-16", mag_limit=6.5)],
   min_ok=2, note="C/1457 L1.")
ev("E1457c", "cn-ming-055;korea-japan-216", "Chinese;Korean", [
    O("1457-10-26", BJ, "Jiao, zeta Vir / Pingdao, dawn 10-26", mansion="角", sky="dawn_east", **C(201, -2, 6))],
   note="C/1457 T1?")
ev("E1458", "cn-ming-056;korea-japan-217;korea-japan-218;korea-japan-219", "Chinese;Korean", [
    O("1458-12-24", BJ, "Xing(星) 12-24", mansion="星"),
    O("1458-12-27", BJ, "beside Xuanyuan 12-27", asterism="軒轅", asterism_slop=4),
    O("1458-12-31", BJ, "NW star of Guan(爟) 12-31", asterism="爟", asterism_slop=4),
    O("1459-01-12", BJ, "vanished in Dongjing 01-12", mansion="井", mag_limit=6.5),
    O("1459-02-13", KOR, "N of Lou 02-13", **C(30, 28, 9))],
   min_ok=4, note="Westward-moving faint object; Korean series to 1459-04-08 (C/1458 Y1?).")
ev("E1461a", "cn-ming-057", "Chinese", [O("1461-07-30", BJ, "beside Zongzheng (Tianshi) 07-30", **C(266, 4, 6))],
   note="Diffuse white star 3 d.")
ev("E1461b", "cn-ming-058", "Chinese", [
    O("1461-08-05", BJ, "E dawn in Jing du, tail SW 08-05", mansion="井", sky="dawn_east"),
    O("1461-09-02", BJ, "extinguished 09-02 (visible)", mag_limit=6.5)],
   note="28 d.")
ev("E1462", "cn-ming-059", "Chinese", [
    O("1462-06-29", BJ, "beside Ce (gamma Cas) 06-29", asterism="策", asterism_slop=5),
    O("1462-07-16", BJ, "below Zhongtai 07-16", **C(157, 38, 7))],
   note="Guest star moving westward across the pole.")
ev("E1465", "cn-ming-060;cn-ming-061", "Chinese", [
    O("1465-04-10", BJ, "NW (evening) 3rd month", sky="dusk_west", date_tol_days=14, date_step=2)],
   note="Month precision; 3 zhang tail, ~3 months. Direction only.")
ev("E1468", "cn-ming-062;korea-japan-220;korea-japan-221;korea-japan-222;korea-japan-223;india-tibet-001", "Chinese;Korean;Kashmiri", [
    O("1468-09-18", BJ, "Xing 5 du (dawn) 09-18", mansion="星", du=5, du_tol=3, sky="dawn_east"),
    O("1468-10-12", KOR, "3 chi SW of delta Her (Tianshi E wall N1) 10-12", **C(258.8, 24.8, 5)),
    O("1468-10-16", KOR, "still seen 10-16", mag_limit=6.5)],
   min_ok=2, lit={"C/1468 S1": "Hasegawa & Nakano 1995 (linked to C/1337 M1; neither in orbit set)"}, note="C/1468 S1.")
ev("E1472", "cn-ming-063;korea-japan-224;korea-japan-225;korea-japan-226;korea-japan-227;korea-japan-228;korea-japan-229;korea-japan-230;korea-japan-231;korea-japan-232;korea-japan-233;korea-japan-234;korea-japan-235;korea-japan-236;korea-japan-237",
   "Chinese;Korean", [
       O("1472-01-11", KOR, "above Tiantian in Jiao du 01-11", mansion="角", asterism="天田", asterism_slop=6),
       O("1472-01-17", KOR, "below Zhouding in Jiao du 01-17", mansion="角", **C(200, 24, 8), date_tol_days=0.5, date_step=0.25),
       O("1472-01-22", KOR, "Huagai/Gang 01-22", asterism="華蓋", asterism_slop=6, date_tol_days=0.5, date_step=0.25),
       O("1472-01-23", KOR, "N of Wangliang 01-23", **C(10, 65, 9), date_tol_days=0.5, date_step=0.25),
       O("1472-01-26", KOR, "S of Kui 01-26", **C(15, 18, 9)),
       O("1472-02-03", KOR, "below Waiping 02-03", **C(15, 0, 8)),
       O("1472-02-11", KOR, "Tianhun 02-11", **C(10, -14, 8))],
   min_ok=5, lit={"C/1471 Y1": "Regiomontanus; no orbit link to a modern comet"},
   note="C/1471 Y1 great comet, Earth approach ~0.07 AU 1472-01-22.")
ev("E1485", "cn-ming-064", "Chinese", [], scan_it=False,
   note="Chenghua 21/1/1 'star anomaly' = daytime fireball; memorial calls it a comet. No position; not tested.")
ev("E1490", "cn-ming-065;korea-japan-238;korea-japan-239;korea-japan-240;korea-japan-241;korea-japan-242;korea-japan-243;korea-japan-244;korea-japan-245;korea-japan-246;korea-japan-248;korea-japan-249;korea-japan-250;korea-japan-252;korea-japan-253;korea-japan-255;korea-japan-256",
   "Chinese;Korean", [
       O("1490-12-31", BJ, "S of Tianjin 12-31", **C(305, 30, 10)),
       O("1491-01-09", KOR, "Wei(危)11du NPD76.5 01-09", mansion="危", du=11, du_tol=2, dec_range=(npd_dec(76.5) - 2, npd_dec(76.5) + 2)),
       O("1491-01-10", KOR, "Wei 14du NPD79 01-10", mansion="危", du=14, du_tol=2, dec_range=(npd_dec(79) - 2, npd_dec(79) + 2)),
       O("1491-01-11", KOR, "Shi 2du NPD81 01-11", mansion="室", du=2, du_tol=2, dec_range=(npd_dec(81) - 2, npd_dec(81) + 2)),
       O("1491-01-12", KOR, "Shi 4.5du NPD84 01-12", mansion="室", du=4.5, du_tol=2, dec_range=(npd_dec(84) - 2, npd_dec(84) + 2)),
       O("1491-01-17", KOR, "S of Bi(壁) 01-17", **C(5, 5, 8)),
       O("1491-01-23", KOR, "at W2 star of Tiancang (eta Cet) 01-23", **C(17.1, -10.2, 4)),
       O("1491-01-31", KOR, "at E1 star of Tiancang 01-31", **C(27, -11, 5))],
   min_ok=6, lit={"2003 EH1": "Jenniskens 2004; Micheli et al. 2008 (Quadrantid parent; not in orbit set)",
                  "12P/Pons-Brooks": "Williams & Wu 1993 linked C/1385 U1-C/1490 Y1 (superseded)"},
   note="C/1490 Y1 main comet; Korean armillary measurements (du, NPD).")
ev("E1491b", "korea-japan-247;korea-japan-250;korea-japan-251;cn-ming-066", "Korean;Chinese", [
    O("1491-01-16", KOR, "in W wall 4th star of Tianshi (from N: gamma Ser) 01-16", sky="dawn", **C(239.1, 15.7, 6)),
    O("1491-01-19", BJ, "in Tianshi, moving SE 01-19 (CN)", sky="dawn", asterism="天市", asterism_slop=3),
    O("1491-01-25", KOR, "NE of E wall 3rd star (from N: mu Her) 5th watch 01-25", sky="dawn", **C(269, 30, 6))],
   min_ok=2, note="Second moving object (very faint, morning). Numbering of wall stars from the NORTH end. See E1491b_S for southern numbering.")
ev("E1491b_S", "korea-japan-247;korea-japan-250;korea-japan-251;cn-ming-066", "Korean;Chinese", [
    O("1491-01-16", KOR, "in W wall 4th star of Tianshi (from S: eps Ser) 01-16", sky="dawn", **C(237.7, 4.5, 6)),
    O("1491-01-19", BJ, "in Tianshi, moving SE 01-19 (CN)", sky="dawn", asterism="天市", asterism_slop=3),
    O("1491-01-25", KOR, "NE of E wall 3rd star (from S: eta Ser) 5th watch 01-25", sky="dawn", **C(277, 0, 6))],
   min_ok=2, note="Second moving object, wall stars numbered from the SOUTH end.")
ev("E1491c", "korea-japan-253;korea-japan-254;korea-japan-255;cn-ming-066", "Korean;Chinese", [
    O("1491-01-30", BJ, "below Tiancang heading for Bi 01-30 (CN)", **C(15, -20, 9)),
    O("1491-02-05", KOR, "E of W2/W3 star of Tiancang 02-05", **C(21, -10, 5)),
    O("1491-02-11", KOR, "W of Tiancang, very faint 02-11", **C(2, -10, 7))],
   min_ok=2, note="Third object (faint star near west part of Tiancang, moving west), Korean 12/28-1/4 and Chinese 'below Tiancang towards Bi'.")
ev("E1495", "cn-ming-067", "Chinese", [
    O("1495-01-07", BJ, "beside Tianjiang 01-07", asterism="天江", asterism_slop=5),
    O("1495-02-20", BJ, "entered Wei(危) 02-20", mansion="危")],
   note="Slow eastward guest star, 44 d.")
ev("E1499", "cn-ming-068;korea-japan-257", "Chinese;Korean", [
    O("1499-08-16", BJ, "Zong stars in Tianshi 08-16", asterism="天市", asterism_slop=3, dec_range=(5, 45)),
    O("1499-08-27", KOR, "very close to Ziwei 08-27", asterism="紫宮", asterism_slop=6),
    O("1499-09-06", BJ, "left Ziwei W wall at Shaofu 09-06", **C(165, 67, 12))],
   min_ok=3, note="C/1499 Q1, crossed the polar region.")
ev("E1500", "cn-ming-069;korea-japan-258;korea-japan-259;korea-japan-260;korea-japan-261", "Chinese;Korean", [
    O("1500-05-08", BJ, "above Leibizhen 05-08", sky="dawn", **C(345, -8, 10)),
    O("1500-05-18", KOR, "in Yingshi(室), tail SW 05-18", mansion="室", sky="dawn"),
    O("1500-06-17", KOR, "above Nushi in Ziwei 06-17", asterism="紫宮", asterism_slop=6),
    O("1500-07-01", KOR, "last seen 07-01", mag_limit=6.5)],
   min_ok=3, note="OUTSIDE ERA (1500): C/1500 H1, tested only for the Tebbutt (C/1861 J1) question.")


# ---------------------------------------------------------------- candidates
def ydate(s):
    s = s.strip().lstrip("+")
    neg = s.startswith("-")
    if neg:
        s = s[1:]
    p = s.split("-")
    return astro.parse_date(("-" if neg else "") + "-".join(p[:3]))


def load_returns():
    rows = []
    for r in csv.DictReader(open(PRED, encoding="utf-8")):
        if r["name"].split("/")[0] in ("1P", "12P", "55P", "109P"):
            continue
        if not r["win_3sig_lo"] or "before" in r["T_nbody"]:
            continue
        try:
            lo, hi = ydate(r["win_3sig_lo"]), ydate(r["win_3sig_hi"])
        except Exception:
            continue
        if not r["nbody_q"] or not r["nbody_P_osc_y"]:
            continue
        q = float(r["nbody_q"]); P = float(r["nbody_P_osc_y"])
        a = P ** (2 / 3)
        e = 1 - q / a
        M1 = float(r["M1"]) if r["M1"] else 6.0
        c = dict(name=r["name"], q=q, e=e, i=float(r["nbody_i"]), om=float(r["nbody_om"]),
                 w=float(r["nbody_w"]), tp=float(r["T_nbody_jd"]), per_y=P, M1=M1)
        rows.append(dict(comet=c, n=int(r["n_back"]), lo=lo, hi=hi, Tn=float(r["T_nbody_jd"]),
                         M1_source=r["M1_source"], naked=r["naked_eye"]))
    return rows


PERIODIC = ["1P/Halley", "12P/Pons-Brooks", "55P/Tempel-Tuttle", "109P/Swift-Tuttle"]
_pcache = {}


def periodic_for(name, jd):
    c = load_comet(name)
    key = (name, round(jd / 200))
    if key not in _pcache:
        _pcache[key] = comet_for_return(c, jd)
    return _pcache[key]


def obs_jds(e):
    return [o.jd_ut() for o in e["obs"]]


def peak_and_duration(c, T, obs):
    """peak mag over the record span (+-0) and visibility fraction (m<=5.5, elong>=20)."""
    jds = [o.jd_ut() for o in obs]
    j0, j1 = min(jds), max(jds)
    ts = np.arange(j0, j1 + 0.5, 1.0)
    g = [astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], np.array([T]), float(astro.ut_to_tt(t))) for t in ts]
    mags = np.array([float(astro.comet_magnitude(c.get("M1") or 6.0, x["r"], x["delta"], 4.0)[0]) for x in g])
    el = np.array([float(x["elong"][0]) for x in g])
    vis = (mags <= MAG_LIMIT) & (el >= 20)
    return float(mags.min()), float(vis.mean()), float(min(float(x["delta"][0]) for x in g))


def run_event(e, returns, log):
    jds = obs_jds(e)
    d0, d1 = min(jds), max(jds)
    lo_s, hi_s = d0 - 400, d1 + 400
    nobs = len(e["obs"]); min_ok = e["min_ok"] or nobs
    cands = []
    for r in returns:
        if r["hi"] >= d0 - 365 and r["lo"] <= d1 + 365:
            cands.append((r["comet"], r["n"], max(lo_s, r["lo"]), min(hi_s, r["hi"]), r["hi"] - r["lo"], r))
    for nm in PERIODIC:
        c = periodic_for(nm, (d0 + d1) / 2)
        Tn = c.get("T_nbody", c["tp"])
        if abs(Tn - (d0 + d1) / 2) < 3 * 365:
            cands.append((c, "nbody", lo_s, hi_s, hi_s - lo_s, dict(Tn=Tn, naked="periodic")))
    out = []
    for c, n, a, b, wlen, r in cands:
        if b <= a:
            continue
        t0 = time.time()
        res = scan(c, e["obs"], a, b, step=2.0, min_ok=min_ok)
        Tgrid = res["T"]
        hits = Tgrid[res["mask"]]
        centres = list(hits) if len(hits) else [res["best_any_T"]]
        # refine at 0.25 d around coarse hits (merged) and best near-miss
        grid = set()
        for t in centres + [res["best_any_T"]]:
            for x in np.arange(t - 6, t + 6.01, 0.25):
                if a <= x <= b:
                    grid.add(round(x * 4) / 4)
        fine = scan(c, e["obs"], T_grid=np.array(sorted(grid)), min_ok=min_ok)
        dt = time.time() - t0
        ok_days = float(fine["mask"].sum()) * 0.25
        if fine["solutions"]:
            s = fine["solutions"][0]
            Tb = s["T_best"]
            pm, visf, dmin = peak_and_duration(c, Tb, e["obs"])
            T_range = f"{astro.fmt_jd(min(x['T_start'] for x in fine['solutions']), True)}..{astro.fmt_jd(max(x['T_end'] for x in fine['solutions']), True)}"
            row = dict(comet=c["name"], n=n, T_best=s["T_best_str"], T_range=T_range, n_ok=s["n_ok"], ok_days=ok_days,
                       wfrac=ok_days / max(wlen, 1.0), peak=pm, visf=visf, dmin=dmin, sep=s["total_sep"],
                       failed=s["failed"], nsol=fine["n_solutions"], scanned=(b - a), Tn=r.get("Tn"),
                       naked=r.get("naked"), obsdetail=s["obs"])
            out.append(row)
            log.append(f"  FIT {c['name']} n={n}: T {T_range} best {s['T_best_str']} ok {ok_days:.2f} d of window {wlen:.0f} d "
                       f"(scanned {b - a:.0f} d) sep {s['total_sep']:.1f} n_ok {s['n_ok']}/{nobs} failed {s['failed']} peak m {pm:.1f} visfrac {visf:.2f} dmin {dmin:.2f} [{dt:.1f}s]")
        else:
            log.append(f"  no  {c['name']} n={n}: best-any {astro.fmt_jd(fine['best_any_T'], True)} sep {fine['best_any_sep']:.1f} [{dt:.1f}s]")
    return out, len(cands)


def classify(e, row):
    for k, ref in e["lit"].items():
        if k.split()[0] in row["comet"]:
            return "KNOWN-CONFIRMED", ref
    return "NEW-CANDIDATE", ""


def strength(e, row, npos):
    if npos == 0:
        return "no-position"
    if row["wfrac"] < 0.002 and npos >= 2:
        return "strong"
    if row["wfrac"] < 0.01 and npos >= 2:
        return "moderate"
    return "weak"


def npos_of(e):
    return sum(1 for o in e["obs"] if (o.mansion or o.asterism or o.ra is not None or o.ra_range or o.dec_range))


def main(sel):
    returns = load_returns()
    print(f"LPC returns with valid windows: {len(returns)}")
    rows = []
    for e in EV:
        if sel and e["id"] not in sel:
            continue
        jds = [o.jd_ut() for o in e["obs"]]
        first = astro.fmt_jd(min(jds)) if jds else ""
        last = astro.fmt_jd(max(jds)) if jds else ""
        pos_used = " | ".join(o.label for o in e["obs"])
        base = dict(event_id=e["id"], record_ids=e["recs"], date_first=first[:11], date_last=last[:11],
                    cultures=e["cultures"], positions_used=pos_used)
        npos = npos_of(e)
        log = []
        if not e["scan"] or npos == 0:
            print(f"\n== {e['id']}: not scanned ({e['note']})")
            rows.append(dict(base, comet="", return_n="", T_best="", T_range_fit="", n_obs_ok="", n_obs_total=len(e["obs"]),
                             window_fraction="", peak_mag="", classification="UNMATCHED",
                             literature_ref="; ".join(f"{k}: {v}" for k, v in e["lit"].items()),
                             notes="not tested: " + e["note"]))
            continue
        t0 = time.time()
        fits, ncand = run_event(e, returns, log)
        print(f"\n== {e['id']} ({first[:11]}..{last[:11]}) {len(e['obs'])} obs (positional {npos}), min_ok={e['min_ok'] or len(e['obs'])}; "
              f"{ncand} candidate comets; {len(fits)} fit; {time.time() - t0:.0f}s")
        print("\n".join(log))
        lit_hit = False
        for f in sorted(fits, key=lambda f: f["wfrac"]):
            cl, ref = classify(e, f)
            lit_hit |= cl == "KNOWN-CONFIRMED"
            st = strength(e, f, npos)
            if cl == "NEW-CANDIDATE" and st == "weak":
                cl = "NEW-CANDIDATE"   # kept, flagged weak in notes
            det = "; ".join(f"{o['label']}: RA {o['ra_date']:.0f} Dec {o['dec_date']:+.0f} m {o['mag']:.1f} el {o['elong']:.0f} D {o['delta']:.2f}" for o in f["obsdetail"])
            rows.append(dict(base, comet=f["comet"], return_n=f["n"], T_best=f["T_best"], T_range_fit=f["T_range"],
                             n_obs_ok=f["n_ok"], n_obs_total=len(e["obs"]), window_fraction=f"{f['wfrac']:.5f}",
                             peak_mag=f"{f['peak']:.1f}", classification=cl, literature_ref=ref,
                             notes=f"strength={st}; allowed {f['ok_days']:.2f} d of 3sig window; failed={f['failed']}; "
                                   f"visible(m<=5.5,el>=20) {f['visf']:.0%} of record span; min Delta {f['dmin']:.2f} AU; "
                                   f"N-body nominal T {astro.fmt_jd(f['Tn'], True) if f['Tn'] else ''}; {e['note']} || {det}"))
        missing = [k for k in e["lit"] if not any(k.split()[0] in f["comet"] for f in fits)]
        if not fits:
            rows.append(dict(base, comet="", return_n="", T_best="", T_range_fit="", n_obs_ok="", n_obs_total=len(e["obs"]),
                             window_fraction="", peak_mag="", classification="UNMATCHED",
                             literature_ref="; ".join(f"{k}: {v}" for k, v in e["lit"].items()),
                             notes=f"{ncand} candidate returns scanned, none fits (min_ok={e['min_ok'] or len(e['obs'])}). {e['note']}"))
    return rows


COLS = "event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes".split(",")

if __name__ == "__main__":
    sel = sys.argv[1:]
    t0 = time.time()
    rows = main(sel)
    if not sel:
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=COLS)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, "") for k in COLS})
        print(f"\nwrote {OUT} ({len(rows)} rows)")
    print(f"total runtime {time.time() - t0:.0f}s")
