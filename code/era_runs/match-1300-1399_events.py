"""Event definitions (records dated 1300-1399) for agent match-1300-1399.

Each event: id, record_ids, cultures, positions_used (text), lit (literature comet or ''),
obs (list of match.Observation), min_ok, kind ('pos' = has mansion/asterism,
'dir' = direction only, 'none' = no positional constraint), dur (recorded days or None).
Dates: Julian, from the record CSVs; ganzhi offsets computed with (JDN+49) mod 60.
"""
import sys, os
ORB = "/mnt/project-files/comets/orbits/code/"
sys.path.insert(0, ORB)
import astro
import match
from match import Observation as _O

DADU = dict(lat=39.9, lon=116.4)      # Yuan capital (to 1368)
NANJING = dict(lat=32.05, lon=118.8)  # Ming capital from 1368
KAESONG = dict(lat=37.97, lon=126.55) # Goryeo capital
CAIRO = dict(lat=30.05, lon=31.25)

DEFAULT_MAG = 5.0     # soft brightness filter on each sighting (M1 mostly unknown)
FADE_MAG = 6.5        # for last-seen / "faint" sightings

# custom asterisms not in mansions.py: (ra_J2000, dec_J2000, radius) deg
CUSTOM = {
    "上台": (135.0, 48.0, 4.0),          # iota, kappa UMa
    "少宰": (246.0, 61.5, 3.0),          # eta Dra (east wall of Ziwei)
    "上宰": (240.0, 58.6, 3.0),          # theta Dra
    "紫微東垣": (262.0, 64.0, 14.0),      # east wall of Ziwei (iota..zeta Dra .. Cep)
    "太微東垣": (192.0, 6.0, 9.0),        # eta, gamma, delta, epsilon Vir + Com
    "右執法": (177.7, 1.8, 3.0),          # beta Vir
    "天廟": (145.0, -30.0, 9.0),          # Ant/Pyx
    "外屏": (15.0, 7.0, 7.0),            # delta, epsilon, zeta Psc
    "杵(危)": (335.0, 45.0, 7.0),        # 杵 in Wei(危) lodge, Lac/Cyg  (hypothesis A)
    "杵(箕)": (262.0, -48.0, 7.0),       # 杵 in Ji(箕) lodge, Ara        (hypothesis B)
}


def O(date, ast=None, **kw):
    """Observation with custom-asterism support (converted to J2000 ra/dec/radius)."""
    kw.setdefault("mag_limit", DEFAULT_MAG)
    if ast is not None:
        if ast in CUSTOM:
            ra, dec, r = CUSTOM[ast]
            kw.update(ra=ra, dec=dec, radius=r + kw.pop("asterism_slop", 3.0), frame="j2000")
        else:
            kw["asterism"] = ast
    kw.setdefault("label", f"{date} {ast or kw.get('mansion') or kw.get('sky') or 'visible'}"
                  + (f"{kw['du']}du" if kw.get('du') is not None else ""))
    return _O(date, **kw)


def gz_date(base, gz_target):
    """First date on/after `base` whose ganzhi index is gz_target."""
    jd = astro.parse_date(base)
    jdn = int(jd + 0.5)
    g0 = (jdn + 49) % 60
    return astro.fmt_jd(jd + (gz_target - g0) % 60)


GZ = {n: i for i, n in enumerate(
    [a + b for a, b in zip("甲乙丙丁戊己庚辛壬癸" * 6, "子丑寅卯辰巳午未申酉戌亥" * 5)])}


def events():
    E = []

    def ev(eid, recs, cultures, pos, obs, min_ok=None, kind="pos", lit="", dur=None, note=""):
        E.append(dict(id=eid, records=recs, cultures=cultures, positions=pos, obs=obs,
                      min_ok=min_ok if min_ok is not None else max(1, len(obs) - (1 if len(obs) >= 3 else 0)),
                      kind=kind, lit=lit, dur=dur, note=note))

    # ---- 1301 Halley
    ev("E1301", "cn-ming-004;korea-japan-144;korea-japan-145;korea-japan-146;korea-japan-147",
       "Chinese(Yuan);Korean(Goryeo)",
       "09-14 北斗/紫微(K); 09-16 井24.40du(C); 09-18 北斗(K); 10-01 天市(K, ±3d); 10-09 天市(K); 10-31 天市 end(C)",
       [O("1301-09-14", "北斗", **KAESONG), O("1301-09-16", mansion="井", du=24.4, **DADU),
        O("1301-09-18", "北斗", **KAESONG), O("1301-10-01", "天市垣", date_tol_days=3, **KAESONG),
        O("1301-10-09", "天市垣", **KAESONG), O("1301-10-31", "天市垣", mag_limit=FADE_MAG, **DADU)],
       min_ok=4, lit="1P/Halley", dur=46,
       note="Korean 北斗 dates 09-14/09-18 precede the Chinese Jing discovery and fail for every T; tolerated via min_ok=4")
    # ---- 1304 Feb
    ev("E1304a", "cn-ming-005;cn-ming-006;korea-japan-148;korea-japan-149", "Chinese(Yuan);Korean",
       "02-03 室11du(C); 02-03 west dusk(K); 02-07 奎(C,K); ~04-18 紫微 end(C, ±10d)",
       [O("1304-02-03", mansion="室", du=11, **DADU), O("1304-02-03", sky="dusk_west", **KAESONG),
        O("1304-02-07", mansion="奎", **DADU),
        O("1304-04-18", "紫微垣", date_tol_days=10, date_step=2, mag_limit=FADE_MAG, **DADU)],
       min_ok=3, dur=74)
    # ---- 1304 Dec
    ev("E1304b", "korea-japan-150;korea-japan-151;korea-japan-152;korea-japan-153", "Korean",
       "12-24 虛-危; 12-27 虛; 12-29 虛; 12-30 危",
       [O("1304-12-24", mansion="虛", ra_slop=6, **KAESONG), O("1304-12-27", mansion="虛", **KAESONG),
        O("1304-12-29", mansion="虛", **KAESONG), O("1304-12-30", mansion="危", **KAESONG)], min_ok=3)
    ev("E1307", "korea-japan-154", "Korean", "08-24 尾", [O("1307-08-24", mansion="尾", **KAESONG)])
    ev("E1313", "cn-ming-007;korea-japan-155", "Chinese(Yuan);Korean", "04-13 東井 (K 'east' ignored: Jing is an evening object in April)",
       [O("1313-04-13", mansion="井", **DADU)],
       lit="12P/Pons-Brooks (computed 1313, ruled out by Meyer et al. 2020)")
    ev("E1315", "cn-ming-008", "Chinese(Yuan)",
       "10-29 太微; 11-28 紫微 (丙午); 1316-03-11 壁 end (±15d)",
       [O("1315-10-29", "太微垣", **DADU), O(gz_date("1315-10-29", GZ["丙午"]), "紫微垣", **DADU),
        O("1316-03-11", mansion="壁", ra_slop=8, date_tol_days=15, date_step=3, mag_limit=FADE_MAG, **DADU)],
       min_ok=2, dur=134)
    ev("E1326", "cn-ming-009", "Chinese(Yuan)", "none (amnesty edict, winter 1326/27)", [], kind="none")
    # ---- 1337 great comet
    b = "1337-06-26"
    ev("E1337", "cn-ming-010;cn-ming-011;korea-japan-156..161", "Chinese(Yuan);Korean",
       "05-04 王良(C, doubtful); 06-26 昴5du NE dawn(C); 06-29 NE(K); 07-02 華蓋/勾陳(K); 07-04 入紫微(己卯); 07-07 華蓋(壬午); "
       "07-10 勾陳(乙酉); 07-22 紫微東垣(K); 07-27 貫索(戊戌); 07-29 天市(K); 08-01 天市(癸卯); 08-19 鍵閉(辛酉)",
       [O("1337-05-04", "王良", **DADU),
        O(b, mansion="昴", du=5, sky="dawn", **DADU), O("1337-06-29", sky="dawn_east", **KAESONG),
        O("1337-07-02", "華蓋", asterism_slop=8, **KAESONG),
        O(gz_date(b, GZ["己卯"]), "紫微垣", **DADU), O(gz_date(b, GZ["壬午"]), "華蓋", **DADU),
        O(gz_date(b, GZ["乙酉"]), "勾陳", **DADU), O("1337-07-22", "紫微東垣", **KAESONG),
        O(gz_date(b, GZ["戊戌"]), "貫索", **DADU), O("1337-07-29", "天市垣", **KAESONG),
        O(gz_date(b, GZ["癸卯"]), "天市垣", **DADU), O(gz_date(b, GZ["辛酉"]), "鍵閉", asterism_slop=5, mag_limit=FADE_MAG, **DADU)],
       min_ok=10, lit="C/1337 M1 (orbit not in set; linked to C/1468 S1 by Hasegawa & Nakano 1995)", dur=63)
    ev("E1340", "cn-ming-012;korea-japan-162;korea-japan-163", "Chinese(Yuan);Korean",
       "03-24 房7du(C); 03-25 E dawn(K); 03-29 E dawn(K); ~04-10 太微 (K, ±14d)",
       [O("1340-03-24", mansion="房", du=7, du_tol=3, **DADU), O("1340-03-25", sky="dawn_east", **KAESONG),
        O("1340-03-29", sky="dawn_east", **KAESONG),
        O("1340-04-10", "太微垣", date_tol_days=14, date_step=2, mag_limit=FADE_MAG, **KAESONG)],
       min_ok=3, dur=32)
    ev("E1345", "korea-japan-164;korea-japan-165", "Korean", "07-31 紫微; 08-03 N of 北河",
       [O("1345-07-31", "紫微垣", **KAESONG), O("1345-08-03", "北河", asterism_slop=10, **KAESONG)])
    ev("E1350", "cn-ming-013", "Chinese(Yuan)", "1350-12-21 婁 (probably misplaced copy of E1351)",
       [O("1350-12-21", mansion="婁", **DADU)])
    b = "1351-11-24"
    ev("E1351", "cn-ming-014", "Chinese(Yuan)", "11-24 奎; 11-26 婁; 11-27 胃; 11-28 胃; 11-29 昴; 11-30 畢 faint",
       [O(b, mansion="奎", **DADU), O(gz_date(b, GZ["癸丑"]), mansion="婁", **DADU),
        O(gz_date(b, GZ["甲寅"]), mansion="胃", **DADU), O(gz_date(b, GZ["乙卯"]), mansion="胃", **DADU),
        O(gz_date(b, GZ["丙辰"]), mansion="昴", **DADU), O(gz_date(b, GZ["丁巳"]), mansion="畢", mag_limit=FADE_MAG, **DADU)],
       min_ok=5, lit="C/1351 W1 (orbit not in set)", dur=6)
    ev("E1356a", "korea-japan-166", "Korean", "guest star near the Moon (no usable position)", [], kind="none")
    ev("E1356b", "cn-ming-015", "Chinese(Yuan)", "09-21 張17.10du due E dawn; ~11-04 end NW (faint)",
       [O("1356-09-21", mansion="張", du=17.1, sky="dawn_east", **DADU),
        O("1356-11-04", mag_limit=FADE_MAG, date_tol_days=4, date_step=2, **DADU)], min_ok=2, dur=44)
    ev("E1360", "cn-ming-016", "Chinese(Yuan)", "03-18 E dawn", [O("1360-03-18", sky="dawn_east", **DADU)], kind="dir")
    b = "1362-03-05"
    ev("E1362a", "cn-ming-017", "Chinese(Yuan)", "03-05 危7.20du; 03-17 離宮 west star; 04-01 昴6du (after passing Sun)",
       [O(b, mansion="危", du=7.2, **DADU), O(gz_date(b, GZ["丁酉"]), "離宮", **DADU),
        O(gz_date(b, GZ["壬子"]), mansion="昴", du=6, **DADU)], min_ok=2, lit="C/1362 E1 (orbit not in set)", dur=33)
    ev("E1362b", "cn-ming-018", "Chinese(Xin Yuan shi)", "04-25 虛-危 guest star, 40+ d",
       [O("1362-04-25", mansion="虛", ra_slop=8, **DADU)], dur=40)
    ev("E1362c", "cn-ming-019;korea-japan-167", "Chinese(Yuan);Korean", "06-29 紫微 at 牛2.90du (C); 06-29 below 華蓋 (K); 07-06 上宰 (C, tail)",
       [O("1362-06-29", "紫微垣", mansion="牛", du=2.9, du_tol=3, **DADU), O("1362-06-29", "華蓋", asterism_slop=10, **KAESONG),
        O(gz_date("1362-06-29", GZ["戊子"]), "上宰", asterism_slop=10, **DADU)], min_ok=2, dur=34)
    ev("E1363a", "cn-ming-020", "Chinese(Xin Yuan shi)", "03-16 E dawn", [O("1363-03-16", sky="dawn_east", **DADU)], kind="dir")
    ev("E1363b", "korea-japan-168", "Korean", "seven guest stars together (not a comet)", [], kind="none")
    ev("E1364", "korea-japan-169", "Korean", "03-30 S of 太微 OR near 大角 (two objects; either)",
       [O("1364-03-30", "太微垣", **KAESONG), O("1364-03-30", "大角", asterism_slop=6, **KAESONG)], min_ok=1)
    ev("E1366a", "cn-ming-021", "Chinese(Yuan)", "08-27 NE dawn", [O("1366-08-27", sky="dawn_east", **DADU)], kind="dir")
    tt = dict(date_tol_days=0.25, date_step=0.05)
    ev("E1366b", "cn-ming-022;korea-japan-170;korea-japan-171", "Chinese(Yuan);Korean",
       "10-25 beside δUMa; 10-26 尾18.50; 10-27 女2.50; 10-28 女9.90; 10-29 虛0.80 (C); 10-26 房 (K)",
       [O("1366-10-25", ra=183.86, dec=57.03, frame="j2000", radius=6.0, label="10-25 δUMa", **tt, **DADU),
        O("1366-10-26", mansion="尾", du=18.5, **tt, **DADU), O("1366-10-27", mansion="女", du=2.5, **tt, **DADU),
        O("1366-10-28", mansion="女", du=9.9, **tt, **DADU), O("1366-10-29", mansion="虛", du=0.8, **tt, **DADU),
        O("1366-10-26", mansion="房", ra_slop=10, **tt, **KAESONG)],
       min_ok=5, lit="55P/Tempel-Tuttle", dur=5)
    ev("E1367", "korea-japan-172", "Korean", "02-20 tail nearly to the ground (no position)", [], kind="none")
    ev("E1368", "cn-ming-023;korea-japan-173..179;cn-ming-024", "Chinese(Ming);Korean",
       "02-07 昴-畢(C); 03-07 W dusk(K); 04-01 W dusk(K); 04-07 大陵(K); 04-08 大陵/卷舌/天船(C,K); 04-13 卷舌(K); 04-16 大陵(K); 04-26 N of 五車 end(C)",
       [O("1368-02-07", mansion="昴", ra_slop=10, **NANJING), O("1368-03-07", sky="dusk_west", **KAESONG),
        O("1368-04-01", sky="dusk_west", **KAESONG), O("1368-04-07", "大陵", **KAESONG),
        O("1368-04-08", "大陵", asterism_slop=6, **NANJING), O("1368-04-13", "卷舌", asterism_slop=5, **KAESONG),
        O("1368-04-16", "大陵", asterism_slop=5, **KAESONG), O("1368-04-26", "五車", asterism_slop=6, mag_limit=FADE_MAG, **NANJING)],
       min_ok=6, lit="C/1368 E1 (orbit not in set)", dur=79)
    ev("E1370a", "korea-japan-180", "Korean", "01-31 NE dawn", [O("1370-01-31", sky="dawn_east", **KAESONG)], kind="dir")
    ev("E1370b", "cn-ming-025", "Chinese(Ming)", "'literary star', no position (month 1370-07/08)", [], kind="none")
    ev("E1373", "cn-ming-026", "Chinese(Ming)", "~05-07 ±15d 紫微 (entered 3 times)",
       [O("1373-05-07", "紫微垣", date_tol_days=15, date_step=3, **NANJING)])
    ev("E1374", "korea-japan-181", "Korean", "03-15 E dawn, 45 d", [O("1374-03-15", sky="dawn_east", **KAESONG)], kind="dir", dur=45)
    ev("E1376", "cn-ming-027;korea-japan-182;korea-japan-183", "Chinese(Ming);Korean",
       "06-22 天倉(C); ~07-01 卷舌 (±8d); 07-12 above 文昌(K); 07-18 4-5chi W of 文昌(K); 08-08 入張 end(C, ±3d)",
       [O("1376-06-22", "天倉", asterism_slop=5, **NANJING), O("1376-07-01", "卷舌", asterism_slop=6, date_tol_days=8, date_step=2, **NANJING),
        O("1376-07-12", "文昌", asterism_slop=8, **KAESONG), O("1376-07-18", "文昌", asterism_slop=8, **KAESONG),
        O("1376-08-08", mansion="張", ra_slop=6, date_tol_days=3, mag_limit=FADE_MAG, **NANJING)],
       min_ok=4, lit="C/1376 M1 (orbit not in set)", dur=47)
    ev("E1378", "cn-ming-028;korea-japan-184;west-122", "Chinese(Ming);Korean;Egyptian(Arabic)",
       "~09-10±15 visible (Cairo); 09-26 NE of 五車(C); 10-01 紫微 W wall/北極(K); 11-10 天市 end(C, ±5d)",
       [O("1378-09-10", date_tol_days=15, date_step=3, **CAIRO), O("1378-09-26", "五車", asterism_slop=10, **NANJING),
        O("1378-10-01", "北極", asterism_slop=10, **KAESONG),
        O("1378-11-10", "天市垣", date_tol_days=5, mag_limit=FADE_MAG, **NANJING)],
       min_ok=3, lit="1P/Halley", dur=45)
    ev("E1380", "korea-japan-185", "Korean", "03-27 white vapour NE dawn", [O("1380-03-27", sky="dawn_east", **KAESONG)], kind="dir")
    ev("E1381A", "korea-japan-186;west-123", "Korean;Egyptian(Arabic)", "11-07 杵 (hyp. A: 危-lodge 杵, Lac/Cyg); Cairo month 10-21..11-19 visible",
       [O("1381-11-07", "杵(危)", **KAESONG), O("1381-11-05", date_tol_days=14, date_step=2, **CAIRO)], min_ok=2, dur=15)
    ev("E1381B", "korea-japan-186;west-123", "Korean;Egyptian(Arabic)", "11-07 杵 (hyp. B: 箕-lodge 杵, Ara; invisible from Korea); Cairo SE",
       [O("1381-11-07", "杵(箕)", min_elong=10, **CAIRO), O("1381-11-05", date_tol_days=14, date_step=2, **CAIRO)], min_ok=2, dur=15)
    ev("E1382", "korea-japan-187", "Korean", "09-19 E wall of 太微", [O("1382-09-19", "太微東垣", **KAESONG)])
    b = "1385-10-23"
    ev("E1385", "cn-ming-029", "Chinese(Ming)", "10-23 太微/右執法/端門; 10-30 翼 (乙酉); 11-04 軍門 in 翼, tail to 天廟 (庚寅)",
       [O(b, "右執法", asterism_slop=5, **NANJING), O(gz_date(b, GZ["乙酉"]), mansion="翼", **NANJING),
        O(gz_date(b, GZ["庚寅"]), mansion="翼", ra_slop=8, mag_limit=FADE_MAG, **NANJING)],
       min_ok=2, lit="12P/Pons-Brooks", dur=12)
    ev("E1388", "cn-ming-030", "Chinese(Ming)", "03-29 東壁", [O("1388-03-29", mansion="壁", **NANJING)])
    ev("E1391", "korea-japan-188;korea-japan-189;cn-ming-031;cn-ming-032;west-124", "Korean;Chinese(Ming);Egyptian(Arabic)",
       "05-11 visible(K); 05-22 near 紫微(K); 05-23 紫微 閶闔/天床 + 六甲/五帝內座 (C); ~06-04±6 evening, sets at midnight, faint (Cairo)",
       [O("1391-05-11", **KAESONG), O("1391-05-22", "紫微垣", asterism_slop=8, **KAESONG),
        O("1391-05-23", "紫微垣", **NANJING), O("1391-06-04", sky="dusk", date_tol_days=6, date_step=2, mag_limit=FADE_MAG, **CAIRO)],
       min_ok=3, dur=20)
    ev("E1392", "korea-japan-190;korea-japan-191", "Korean", "03-18 seen all day; 03-22 seen (no position)", [], kind="none")
    return E


# visibility-only observations for 'none' events (used to list merely compatible comets)
VIS_ONLY = {
    "E1326": [O("1326-12-15", date_tol_days=45, date_step=5, mag_limit=4.0, **DADU)],
    "E1356a": [O("1356-05-03", mag_limit=4.0, **KAESONG)],
    "E1363b": [],
    "E1367": [O("1367-02-20", mag_limit=3.0, **KAESONG)],
    "E1370b": [O("1370-08-06", date_tol_days=15, date_step=3, mag_limit=4.0, **NANJING)],
    "E1392": [O("1392-03-18", mag_limit=1.0, min_elong=10, **KAESONG), O("1392-03-22", mag_limit=4.0, **KAESONG)],
}
