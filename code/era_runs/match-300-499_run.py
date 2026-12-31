"""match-300-499: match East-Asian / Western comet records dated 300-499 AD against
orbits in /mnt/project-files/comets/orbits/ (see ../MATCH_SPEC.md).

Run from /mnt/project-files/comets/orbits/code (imports match, mansions, astro).
  python /mnt/project-files/comets/matches/code/match-300-499_run.py [--only E19-373] [--no-refine]

Outputs /mnt/project-files/comets/matches/match-300-499.csv  (+ a raw json dump in code/).
"""
import sys, csv, json, math, time, argparse
sys.path.insert(0, "/mnt/project-files/comets/orbits/code")
import numpy as np
import match, mansions, astro
from match import Observation

OUT_CSV = "/mnt/project-files/comets/matches/match-300-499.csv"
RAW_JSON = "/mnt/project-files/comets/matches/code/match-300-499_raw.json"
PRED = "/mnt/project-files/comets/orbits/predicted_returns.csv"
PERIODIC = "/mnt/project-files/comets/matches/code/match-300-499_periodic_passages.json"

# v3: E49 Dizuo = 五帝座 (Taiwei; text: 入太微逼帝座), not 帝座 (alpha Her); soft mag limits for first/late Halley 451 obs; min_ok 5->4 (the two Wei ganzhi-dated Taiwei obs miss by 5-10 deg at any T; see _log.md)
# v2 (resume 2026-12-15, 2nd resume): byzantine-012 added to E40; untestable E47b (syriac-014), E59 (byzantine-005)
# ---------------------------------------------------------------- observers
LOC = dict(
    luoyang=(34.7, 112.4), jiankang=(32.05, 118.8), pingcheng=(40.1, 113.3), changan=(34.3, 108.9),
    goguryeo=(41.1, 126.2), baekje=(37.5, 127.0), silla=(35.8, 129.2),
    antioch=(36.2, 36.2), rome=(41.9, 12.5), constantinople=(41.0, 29.0), gallaecia=(42.3, -7.9),
    pannonia=(47.7, 18.2),
)

# ---------------------------------------------------------------- calendar helpers
def jd(s):
    return match._to_jd(s)

def gz(index, lo, hi):
    """Julian date string of the day in [lo, hi] whose sexagenary index == index
    (index = (JDN + 49) mod 60)."""
    j0 = int(round(jd(lo))); j1 = int(round(jd(hi)))
    for j in range(j0, j1 + 1):
        if (j + 49) % 60 == index:
            return astro.fmt_jd(j)[:11].strip().lstrip("+")
    raise ValueError((index, lo, hi))

# ---------------------------------------------------------------- position helpers
def M(*names):
    """ra_range spanning the given consecutive mansions (in RA order)."""
    def f(date):
        j = jd(date)
        lo = mansions.mansion_ra_range(names[0], j)[0]
        hi = mansions.mansion_ra_range(names[-1], j)[1]
        return dict(ra_range=(lo, hi))
    return f

def A(name, slop=3.0):
    return lambda date: dict(asterism=name, asterism_slop=slop)

def RD(ra, dec, radius):  # J2000 approximate star position
    return lambda date: dict(ra=ra, dec=dec, radius=radius, frame="j2000")

def DEC(lo, hi):
    return lambda date: dict(dec_range=(lo, hi))

SKY = {
    "E": ["dawn_east", "dusk_east"], "W": ["dusk_west", "dawn_west"],
    "dawn_east": ["dawn_east"], "dusk_west": ["dusk_west"], "dawn": ["dawn"], "dusk": ["dusk"],
}

def ob(date, *pos, tol=0.0, sky=None, loc="jiankang", label="", ra_slop=3.0, mag_limit=4.0,
       min_elong=15.0, alt_dates=(), dec=None):
    """One observation = list of alternative Observation objects (OR-ed)."""
    lat, lon = LOC[loc]
    alts = []
    for d in (date,) + tuple(alt_dates):
        kw = dict(date=d, lat=lat, lon=lon, date_tol_days=tol, date_step=1.0 if tol >= 3 else 0.25,
                  ra_slop=ra_slop, mag_limit=mag_limit, min_elong=min_elong, label=label or d)
        for p in pos:
            kw.update(p(d))
        if dec is not None:
            kw["dec_range"] = dec
        skies = SKY[sky] if sky else [None]
        for s in skies:
            alts.append(Observation(**dict(kw, sky=s)))
    return alts

# ---------------------------------------------------------------- events
def EV(eid, recs, cultures, obs, dur=None, min_ok=None, notes="", lit="", scan=True, date="0461-04-20"):
    return dict(id=eid, recs=recs, cultures=cultures, obs=obs, dur=dur, min_ok=min_ok,
                notes=notes, lit=lit, scan=scan, date=date)

DAY = dict(mag_limit=0.0, min_elong=5.0)  # daytime sighting: needs a very bright comet (soft)

EVENTS = [
    EV("E01", "cn-medieval-042", "Chinese", [ob("0300-04-20", tol=15, loc="luoyang", dec=(-60, 0), label="300-04 south")],
       notes="yaoxing in the south; only declination constraint"),
    EV("E02", "cn-medieval-043;korea-japan-023", "Chinese;Korean(Goguryeo)",
       [ob("0301-01-11", M("牛"), tol=14, ra_slop=8, sky="dawn_east", loc="luoyang", label="301-01 W of Niu, dawn E")],
       notes="west of Qianniu pointing to Tianshi; morning in E (annals); Goguryeo bo in E 12th month"),
    EV("E03", "cn-medieval-044", "Chinese", [ob("0301-06-08", M("虛", "危"), tol=15, loc="luoyang", label="301-06 Qi field Xu-Wei")],
       notes="'field of Qi' fenye = Xu/Wei; fenye is astrological, position weak"),
    EV("E04", "cn-medieval-045;korea-japan-024", "Chinese;Korean(Baekje)",
       [ob("0302-05-28", tol=15, loc="luoyang", label="302-05 daytime", **DAY)],
       notes="seen in daytime; brightness-only (mag<=0 soft). Hasegawa/England Kreutz suspect 302"),
    EV("E05", "cn-medieval-046", "Chinese", [ob("0303-04-18", tol=15, sky="E", loc="luoyang", label="303-04 E")],
       notes="in the east pointing at Santai; direction only"),
    EV("E06", "cn-medieval-047", "Chinese", [ob("0304-07-03", M("畢"), tol=15, loc="luoyang", label="304-07 guest star guards Bi")],
       notes="stationary guest star in Bi (low confidence; planet/nova?)"),
    EV("E07", "cn-medieval-048", "Chinese", [ob("0305-09-20", M("昴", "畢"), tol=15, loc="luoyang", label="305-09 Mao-Bi")],
       notes="bo in Mao and Bi; ~2 months before E08 (Beidou) - tested also jointly in E07+08"),
    EV("E08", "cn-medieval-049", "Chinese", [ob("0305-11-21", A("北斗"), tol=0.5, loc="luoyang", label="305-11-21 Beidou")]),
    EV("E07+08", "cn-medieval-048;cn-medieval-049", "Chinese",
       [ob("0305-09-20", M("昴", "畢"), tol=15, loc="luoyang", label="305-09 Mao-Bi"),
        ob("0305-11-21", A("北斗"), tol=0.5, loc="luoyang", label="305-11-21 Beidou")],
       notes="joint test: is the Sep bo in Mao-Bi the same object as the Nov bo in Beidou?"),
    EV("E09", "korea-japan-025", "Korean(Goguryeo)", [ob("0315-09-15", tol=20, sky="E", dec=(5, 90), loc="goguryeo", label="315-09 NE")],
       notes="bo in NE; direction only (sky E + dec>5)"),
    EV("E10", "cn-medieval-050", "Chinese",
       [ob("0329-08-25", A("北斗"), tol=15, sky="W", loc="jiankang", label="329-08 NW, Beidou")], dur=23,
       notes="bo in NW trespassing (Bei)dou, 23 days"),
    EV("E11", "cn-medieval-051;korea-japan-026;west-045;west-046", "Chinese;Korean(Baekje);Roman",
       [ob("0336-02-16", M("奎"), tol=0.5, sky="dusk_west", loc="jiankang", label="336-02-16 dusk W in Kui")],
       notes="evening comet in Kui; Roman 'comet before Constantine's death (May 337)' probably same. Meyer & Kronk 2025 list 336 as a C/1743 X1 candidate (orbit not in our set)",
       lit="C/1743 X1 candidate 336 (Meyer & Kronk 2025, proposed; orbit not in elements.csv)"),
    EV("E12", "cn-medieval-052", "Chinese", [ob("0340-03-25", A("太微"), tol=0.5, label="340-03-25 Taiwei")]),
    EV("E13", "cn-medieval-053", "Chinese", [ob("0343-12-08", M("亢"), tol=0.5, label="343-12-08 Kang")], notes="7 chi, white"),
    EV("E14", "cn-medieval-054;cn-medieval-055", "Chinese",
       [ob("0349-11-08", M("亢"), tol=0.5, alt_dates=("0350-01-07",), label="349-11-08 (or 350-01-07) Kang"),
        ob("0350-01-29", M("亢"), tol=0.5, label="350-01-29 Kang again")],
       notes="tail 1 zhang pointing W; first date ambiguous (ganzhi not in stated month). Hasegawa/England Kreutz suspect 349"),
    EV("E15", "cn-medieval-056", "Chinese", [ob("0358-06-26", A("天船"), M("胃"), tol=0.5, ra_slop=4, label="358-06-26 Tianchuan in Wei")]),
    EV("E16", "cn-medieval-057", "Chinese",
       [ob("0363-09-09", M("角", "亢"), tol=14, label="363-09 Jiao-Kang"),
        ob("0363-09-23", A("天市", 5), tol=25, label="363-09/10 into Tianshi")],
       notes="bo at Jiao/Kang (Song: Dajiao, Kang) entering Tianshi"),
    EV("E17", "west-047", "Roman", [ob("0363-12-15", tol=30, loc="antioch", label="363/4 winter daytime comets", **DAY)],
       notes="Ammianus: comets seen in daytime, winter 363/364 (plural); brightness only",
       lit="Kreutz fragments X/363 (Sekanina & Kracht 2022, proposed)"),
    EV("E18", "cn-medieval-058", "Chinese",
       [ob("0369-04-07", A("紫宮"), tol=15, label="369-03/04 Zigong W wall"),
        ob("0369-09-02", A("紫宮"), tol=15, label="369-08/09 still there")], dur=148,
       notes="guest star ~5 months, stationary: nova candidate"),
    # --- Bennett candidate: the Former Qin comet, year uncertain (372-374)
    *[EV(f"E19-{y}", "cn-medieval-059", "Chinese(Former Qin)",
         [ob(f"0{y}-06-20", M("尾", "箕"), tol=50, loc="changan", label=f"{y} summer Wei-Ji"),
          ob(f"0{y}-09-20", A("太微", 5), tol=60, loc="changan", label=f"{y} autumn Taiwei"),
          ob(f"0{y}-11-20", M("井"), tol=60, ra_slop=10, loc="changan", label=f"{y} sweeps Dongjing")],
         dur=180, notes=f"Former Qin comet (Banner of Chiyou, >10 zhang), year assumed {y}; summer->winter", )
      for y in (372, 373, 374)],
    EV("E20", "cn-medieval-060;cn-medieval-061", "Chinese",
       [ob("0374-03-04", M("女", "虛"), tol=0.5, label="374-03-04 Nu-Xu"),
        ob("0374-04-02", M("氐"), tol=0.5, label="374-04-02 Di"),
        ob("0374-04-20", M("張"), tol=20, ra_slop=6, label="374-04 ends in Zhang")],
       lit="1P/Halley T 374-02-16 (Yeomans & Kiang 1981; established)", notes="calibration: Halley 374"),
    EV("E21", "cn-medieval-062", "Chinese", [ob("0374-11-19", A("天市"), tol=0.5, label="374-11-19 Tianshi")]),
    EV("E22", "west-048", "Roman", [ob("0375-11-10", tol=10, loc="pannonia", label="375-11 few days before Valentinian's death")],
       notes="no position; brightness-only"),
    EV("E23", "korea-japan-027", "Korean(Goguryeo)", [ob("0383-10-15", tol=15, sky="W", dec=(5, 90), loc="goguryeo", label="383-10 NW")]),
    EV("E24", "cn-medieval-063", "Chinese",
       [ob("0386-04-30", M("斗"), tol=15, label="386-04 Nandou"), ob("0386-07-27", M("斗"), tol=15, label="386-07 still Nandou")],
       dur=89, notes="guest star ~3 months, stationary: SN 386 candidate"),
    EV("E25", "cn-medieval-064;korea-japan-028;west-049;west-050", "Chinese;Korean(Baekje);Byzantine",
       [ob(gz(53, "0390-07-28", "0390-08-26"), A("北河"), tol=0.5, label="390 VII dingsi Beihe (annals)"),
        ob("0390-08-22", A("北河", 6), tol=0.5, label="390-08-22 Beihe-shu"),
        ob(gz(25, "0390-08-27", "0390-09-25"), A("北斗"), tol=0.5, label="390 VIII jichou Beidou"),
        ob("0390-09-17", A("紫宮"), tol=0.5, label="390-09-17 Zigong, vanished")], min_ok=3, dur=26,
       lit="C/389 Q1 / comet of 390 (Kronk; orbit not in elements.csv)",
       notes="Marcellinus: rose in N at cock-crow, 26 days (dated 389); Chinese Aug-Sep 390"),
    EV("E26", "cn-medieval-065", "Chinese(Later Yan)", [ob("0391-07-01", M("尾", "箕"), tol=180, label="c.391 Wei-Ji field (anecdote)")],
       notes="anecdotal, fenye; very weak"),
    EV("E27", "cn-medieval-066", "Chinese",
       [ob("0393-03-13", M("尾"), tol=15, label="393-03 within Wei"), ob("0393-11-05", M("尾"), tol=15, label="393-10/11 still in Wei")],
       dur=237, notes="guest star 8 months, stationary: SN 393 candidate"),
    EV("E28", "korea-japan-029", "Korean(Baekje)", [ob("0395-03-15", tol=15, sky="W", dec=(5, 90), loc="baekje", label="395-03 NW")], dur=20),
    EV("E29", "cn-medieval-068;cn-medieval-067", "Chinese",
       [ob("0395-10-05", M("女"), tol=10, label="395-10 Nu"), ob("0395-10-15", M("虛"), tol=14, label="395-10 Xu"),
        ob("0395-10-25", RD(325.0, -15.0, 8.0), tol=15, label="395-10 reaches Ku (approx)")], min_ok=2,
       notes="pengxing moving SE through Nu, Xu to Ku; Ku position approximated (RA 325, Dec -15 J2000, r 8)"),
    EV("E30", "cn-medieval-069", "Chinese(N.Wei)", [ob("0396-08-05", M("昴"), tol=15, loc="pingcheng", label="396-07/08 Maotou")],
       notes="yellow star in Mao-Bi 50 days earlier (not used)"),
    EV("E31", "cn-medieval-070;korea-japan-030", "Chinese;Korean(Baekje)",
       [ob("0400-03-19", M("奎", "婁"), tol=0.5, label="400-03-19 Kui(-Lou) 3 zhang"),
        ob("0400-03-28", A("閣道"), tol=10, label="400-03 Gedao"),
        ob("0400-04-08", A("魁"), tol=12, label="400-04 Beidou bowl"),
        ob("0400-04-25", A("太微"), tol=15, label="400-04/05 Taiwei, Duanmen")], min_ok=3, dur=36),
    EV("E32", "korea-japan-031", "Korean(Silla)", [ob("0400-09-15", tol=18, sky="E", loc="silla", label="400-09 E")]),
    EV("E33", "cn-medieval-071", "Chinese",
       [ob("0401-01-02", A("貫索", 5), tol=0.5, label="401-01-02 Guansuo"), ob("0401-01-15", A("天津", 5), tol=15, label="401-01 Tianjin")],
       notes="CrB->Tianshi->Tianjin (eastward); second date assumed"),
    EV("E34", "cn-medieval-072", "Chinese",
       [ob("0402-11-25", A("太微", 10), tol=15, label="402-11 W of Taiwei"), ob("0403-01-24", A("太微"), tol=15, label="403-01 into Taiwei")],
       dur=59, notes="guest star like powdered floss moving E"),
    EV("E35", "cn-medieval-073;korea-japan-032", "Chinese;Korean(Baekje)",
       [ob(gz(17, "0415-05-24", "0415-06-22"), A("天市"), tol=1, loc="pingcheng", label="415 IV xinsi Tianshi (Wei)"),
        ob("0415-06-24", A("天市"), tol=0.5, label="415-06-24 Tianshi, N of Fang-Xin")], min_ok=1,
       notes="'appeared twice' in Tianshi; min_ok=1"),
    EV("E36", "cn-medieval-074", "Chinese(N.Wei)", [ob("0415-08-08", M("昴"), tol=0.5, ra_slop=5, dec=(-30, 20), loc="pingcheng", label="415-08-08 S of Mao")]),
    EV("E37", "cn-medieval-075;cn-medieval-076;cn-medieval-077;west-051", "Chinese;Byzantine",
       [ob("0418-06-24", A("魁"), tol=0.5, label="418-06-24 Beidou bowl"),
        ob("0418-09-15", A("太微", 6), tol=0.5, label="418-09-15 W of Taiwei below Shangxiang"),
        ob("0418-11-12", A("太微"), tol=0.5, loc="pingcheng", label="418-11-12 enters Taiwei (Wei)")], min_ok=2, dur=210,
       notes="Philostorgius: seen during eclipse of 418-07-19, then ~4 months; Marcellinus 7 months"),
    EV("E38", "cn-medieval-078;cn-medieval-079;korea-japan-033;cn-medieval-080", "Chinese;Korean(Baekje)",
       [ob("0419-01-26", A("天津", 6), tol=15, loc="pingcheng", label="419-01 Tianjin (Wei; doubtful)"),
        ob("0419-02-17", A("太微", 6), tol=0.5, label="419-02-17 W wall of Taiwei")], min_ok=1),
    EV("E39", "cn-medieval-081", "Chinese(N.Wei)", [ob("0421-02-03", M("翼"), tol=15, loc="pingcheng", label="421-01/02 guest star Yi")]),
    EV("E40", "cn-medieval-082;byzantine-012", "Chinese;Byzantine",
       [ob("0422-03-21", M("虛", "危"), tol=6, sky="dawn", label="422-03 Xu-Wei, morning")],
       notes="three ganzhi (03-16/03-21/03-26); tail toward Tianjin sweeping Hegu; Byzantine (byzantine-012) star sending a ray after cock-crow, 422-03, same object"),
    EV("E41", "cn-medieval-083;cn-medieval-084;west-052", "Chinese;Roman",
       [ob("0422-12-16", M("室", "壁"), tol=3, label="422-12-14/18 Shi-Bi"),
        ob("0423-02-13", M("壁"), tol=0.5, ra_slop=6, dec=(-40, 25), label="423-02-13 S of Dongbi, Tianyuan")], dur=80,
       notes="Wei: swept toward Beidou; Honorius' comet (d. 423-08-15) possibly this"),
    EV("E42", "cn-medieval-085;cn-medieval-086", "Chinese",
       [ob("0423-12-13", M("氐"), tol=0.5, dec=(-10, 40), label="423-12-13 N of Di"),
        ob("0424-01-02", RD(10.9, -18.0, 5.0), tol=15, loc="pingcheng", label="424-01 Tusikong (beta Cet)"),
        ob("0424-01-31", M("危"), tol=15, label="424-01/02 Wei (Song annals)")], min_ok=2,
       notes="tail 4 zhang NW to Dajiao; moved E; Song annals track Di->Wei->Tiancang"),
    EV("E43", "cn-medieval-087", "Chinese(N.Wei)", [ob("0435-06-26", A("軒轅"), tol=15, loc="pingcheng", label="435-06 Xuanyuan")]),
    EV("E44", "cn-medieval-088", "Chinese(N.Wei)", [ob("0436-06-21", M("房"), tol=0.5, loc="pingcheng", label="436-06-21 Fang")]),
    EV("E45", "cn-medieval-089", "Chinese",
       [ob("0442-11-01", A("北斗", 5), tol=0.5, label="442-11-01 Beidou"),
        ob("0442-12-05", A("五車"), tol=20, label="442-12 Wuche"),
        ob("0442-12-25", M("昴", "畢"), tol=20, label="442-12 Bi-Mao"),
        ob("0443-01-31", A("天苑", 6), tol=15, label="443-01/02 ends at Tianyuan")], min_ok=3, dur=100,
       notes="guest star -> broom star, ~100 days; Hydatius/Marcellinus comet Dec 441-442 (E46) possibly same with a 1-yr dating error"),
    EV("E46", "west-053;west-054", "Hispano-Roman;Byzantine", [ob("0441-12-15", tol=16, loc="gallaecia", label="441-12 Hydatius")],
       dur=90, notes="no position; 'several months'"),
    EV("E47", "cn-medieval-090", "Chinese(N.Wei)", [ob("0449-06-21", M("昴"), tol=15, dec=(15, 60), loc="pingcheng", label="449-06 N of Mao")]),
    EV("E48", "cn-medieval-091", "Chinese", [ob("0449-11-11", A("太微"), tol=1, label="449-11 enters Taiwei")]),
    EV("E49", "cn-medieval-092;west-055;west-056", "Chinese;Hispano-Roman;Visigothic",
       [ob("0451-05-17", M("昴"), tol=0.5, ra_slop=5, mag_limit=7.5, label="451-05-17 Mao (Nan shi)"),
        ob("0451-06-29", A("卷舌", 5), tol=14, loc="pingcheng", label="451 V Juanshe (Wei)"),
        ob("0451-06-29", tol=0.5, sky="dawn_east", loc="gallaecia", label="451-06-29 dawn E (Hydatius)"),
        ob("0451-08-01", tol=0.5, sky="dusk_west", loc="gallaecia", mag_limit=6.5, label="451-08-01 evening W (Hydatius)"),
        ob(gz(57, "0451-07-14", "0451-08-13"), A("五帝座", 4), tol=0.5, loc="pingcheng", mag_limit=6.5, label="451 VI xinyou Dizuo (Wei)"),
        ob(gz(21, "0451-08-12", "0451-09-11"), A("太微", 4), tol=0.5, loc="pingcheng", mag_limit=8.0, label="451 VII yiyou Shangxiang (Wei)")],
       min_ok=4, dur=100, lit="1P/Halley T 451-06-28 (Yeomans & Kiang 1981; established)", notes="calibration: Halley 451"),
    EV("E50", "cn-medieval-093", "Chinese(N.Wei)", [ob("0453-03-10", tol=15, sky="W", loc="pingcheng", label="453-03 W")]),
    EV("E51", "cn-medieval-094", "Chinese(N.Wei)", [ob("0459-01-05", M("奎"), tol=15, loc="pingcheng", label="458/9 long star Kui")],
       notes="wavy path turning into white cloud: probably fireball"),
    EV("E52", "cn-medieval-095", "Chinese(N.Wei)", [ob("0460-11-14", A("天倉", 5), tol=15, loc="pingcheng", label="460-11 Tiancang")]),
    EV("E53", "cn-medieval-096", "Chinese(N.Wei)", [], scan=False,
       notes="hundreds of 'long stars' from Tianjin: meteor shower, not scanned"),
    EV("E54", "cn-medieval-097", "Chinese(N.Wei)", [ob("0464-12-29", A("織女", 5), tol=15, loc="pingcheng", label="464-12 Zhinu")]),
    EV("E55", "cn-medieval-098", "Chinese", [ob("0467-02-06", tol=0.5, sky="W", dec=(-60, 0), label="467-02-06 white vapour SW")],
       notes="'white vapour' half the sky; could be zodiacal light/aurora"),
    EV("E56", "cn-medieval-099", "Chinese", [ob("0470-11-06", tol=0.5, sky="E", dec=(-60, 0), label="470-11-06 white vapour SE")]),
    EV("E57", "cn-medieval-100", "Chinese(N.Wei)", [ob("0483-11-30", M("參"), tol=15, ra_slop=8, loc="pingcheng", label="483-11 E of Shen")],
       notes="guest star big as a dou, bo-like"),
    EV("E47b", "syriac-014", "Syriac", [], scan=False, date="0450",
       notes="not testable: year only, no position (speculative comet of 449/450)"),
    EV("E59", "byzantine-005", "Byzantine", [], scan=False, date="0499",
       notes="not testable: year only, no position"),
    EV("E58", "cn-medieval-101", "Chinese(N.Wei)",
       [ob("0498-12-13", A("軒轅", 5), tol=15, loc="luoyang", label="498-12 Xuanyuan"),
        ob("0498-12-28", M("鬼"), tol=15, dec=(-40, 20), loc="luoyang", label="498-12 S of Gui")]),
]

# ---------------------------------------------------------------- candidate orbits
def load_candidates():
    rows = list(csv.DictReader(open(PRED)))
    cands = []
    for r in rows:
        if not r["win_3sig_lo"] or r["T_nbody"].startswith("before"):
            continue
        try:
            lo, hi = jd(r["win_3sig_lo"]), jd(r["win_3sig_hi"])
        except Exception:
            continue
        if not r["nbody_q"] or not r["nbody_P_osc_y"]:
            continue
        c = match.load_comet(r["name"])
        q = float(r["nbody_q"]); P = float(r["nbody_P_osc_y"])
        a = P ** (2.0 / 3.0)
        e = 1 - q / a if a > q else c["e"]
        c.update(q=q, e=e, i=float(r["nbody_i"]), om=float(r["nbody_om"]), w=float(r["nbody_w"]))
        cands.append(dict(comet=c, name=r["name"], n=int(r["n_back"]), lo=lo, hi=hi, Tn=float(r["T_nbody_jd"]),
                          win_days=hi - lo, naked=r["naked_eye"]))
    per = json.load(open(PERIODIC))
    for name, passages in per.items():
        base = match.load_comet(name)
        for k, p in enumerate(passages):
            c = dict(base); c.update(q=p["q"], e=p["e"], i=p["i"], om=p["om"], w=p["w"])
            half = 548.0  # +-1.5 yr around N-body T (no non-grav forces)
            cands.append(dict(comet=c, name=name, n=f"T~{p['T_str'][:11]}", lo=p["T"] - half, hi=p["T"] + half, Tn=p["T"],
                              win_days=2 * half, naked="periodic"))
    # Kreutz family geometry test (orientation of C/1965 S1-A, T free within +-1 yr of the event)
    k = match.load_comet("C/1965 S1-A (Ikeya-Seki)")
    cands.append(dict(comet=k, name="Kreutz-family geometry (C/1965 S1-A orientation)", n="any", lo=-1e9, hi=1e9,
                      Tn=None, win_days=None, naked="family test"))
    return cands

# ---------------------------------------------------------------- scanning
def eval_obs(c, alts, T):
    best = None
    for o in alts:
        r = match.evaluate_obs_with_date_tol(c, o, T)
        if best is None:
            best = r
        else:
            score_new = (~r["ok"]) * 1e6 + r["sep"]
            score_old = (~best["ok"]) * 1e6 + best["sep"]
            upd = score_new < score_old
            best = {k: np.where(upd, r[k], best[k]) for k in best}
    return best

def run_scan(c, obs, T, min_ok):
    per = [eval_obs(c, alts, T) for alts in obs]
    oks = np.array([p["ok"] for p in per]); seps = np.array([p["sep"] for p in per])
    nok = oks.sum(axis=0)
    total = np.sum(np.where(oks, seps, np.minimum(seps, 10.0) + 2.0), axis=0)
    comb = nok >= min_ok
    return per, nok, total, comb

def duration_estimate(c, Tbest, jd_first, lat=34.0):
    """Days around the first sighting with m<=4 and elongation>=20 (contiguous run)."""
    days = np.arange(jd_first - 250, jd_first + 400, 2.0)
    vis = []
    mags = []
    for d in days:
        g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], np.array([Tbest]), float(astro.ut_to_tt(d)))
        m = float(astro.comet_magnitude(c.get("M1") or 6.0, g["r"], g["delta"], c.get("n", 4.0))[0])
        mags.append(m); vis.append(m <= 4.0 and g["elong"][0] >= 20)
    vis = np.array(vis); i0 = int(np.argmin(abs(days - jd_first)))
    if not vis[i0]:
        # nearest visible point within 30 d
        near = np.flatnonzero(vis & (abs(days - jd_first) <= 30))
        if len(near) == 0:
            return 0.0, min(mags)
        i0 = near[0]
    a = i0
    while a > 0 and vis[a - 1]:
        a -= 1
    b = i0
    while b < len(vis) - 1 and vis[b + 1]:
        b += 1
    return float(days[b] - days[a] + 2), float(min(mags))

def scan_event(ev, cand, refine=True):
    obs = ev["obs"]
    jds = [alts[0].jd_ut() for alts in obs]
    d_lo, d_hi = min(jds) - 365.25, max(jds) + 365.25
    lo, hi = max(cand["lo"], d_lo), min(cand["hi"], d_hi)
    if lo >= hi:
        return None
    min_ok = ev["min_ok"] or len(obs)
    c = cand["comet"]
    T = np.arange(lo, hi + 1, 2.0)
    per, nok, total, comb = run_scan(c, obs, T, min_ok)
    if not comb.any():
        return dict(fit=False, best_nok=int(nok.max()), n_scanned=len(T))
    # refine each coarse interval at 0.25 d
    ivs = match._intervals(T, comb)
    sols = []
    fit_days = 0.0
    for i0, i1 in ivs:
        if refine:
            T2 = np.arange(T[i0] - 2.0, T[i1] + 2.0 + 0.125, 0.25)
            per2, nok2, tot2, comb2 = run_scan(c, obs, T2, min_ok)
        else:
            T2, per2, nok2, tot2, comb2 = T[i0:i1 + 1], [{k: v[i0:i1 + 1] for k, v in p.items()} for p in per], nok[i0:i1 + 1], total[i0:i1 + 1], comb[i0:i1 + 1]
        if not comb2.any():
            continue
        step = T2[1] - T2[0] if len(T2) > 1 else 2.0
        fit_days += comb2.sum() * step
        for j0, j1 in match._intervals(T2, comb2):
            seg = np.arange(j0, j1 + 1)
            # prefer most obs satisfied, then least mismatch, then brightest
            score = -nok2[seg] * 1000 + tot2[seg]
            k = seg[int(np.argmin(score))]
            sols.append(dict(T_lo=T2[j0], T_hi=T2[j1], T_best=T2[k], n_ok=int(nok2[k]), sep=float(tot2[k]),
                             mags=[float(p["mag"][k]) for p in per2],
                             ok=[bool(p["ok"][k]) for p in per2],
                             ra=[float(p["ra_date"][k]) for p in per2], dec=[float(p["dec_date"][k]) for p in per2],
                             elong=[float(p["elong"][k]) for p in per2]))
    if not sols:
        return dict(fit=False, best_nok=int(nok.max()), n_scanned=len(T))
    sols.sort(key=lambda s: (-s["n_ok"], s["sep"]))
    return dict(fit=True, sols=sols, fit_days=fit_days, scanned_days=hi - lo, n_scanned=len(T))

# ---------------------------------------------------------------- main
FIELDS = ["event_id", "record_ids", "date_first", "date_last", "cultures", "positions_used", "comet", "return_n", "T_best",
          "T_range_fit", "n_obs_ok", "n_obs_total", "window_fraction", "peak_mag", "classification", "literature_ref", "notes"]

def fmt(j):
    return astro.fmt_jd(j)[:11].strip().lstrip("+")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only"); ap.add_argument("--no-refine", action="store_true")
    a = ap.parse_args()
    cands = load_candidates()
    rows, raw = [], {}
    t0 = time.time()
    for ev in EVENTS:
        if a.only and ev["id"] not in a.only.split(","):
            continue
        base = dict(event_id=ev["id"], record_ids=ev["recs"], cultures=ev["cultures"],
                    positions_used=" | ".join(alts[0].label for alts in ev["obs"]), literature_ref=ev["lit"])
        if ev["obs"]:
            jds = [alts[0].jd_ut() for alts in ev["obs"]]
            base.update(date_first=fmt(min(jds)), date_last=fmt(max(jds)))
        else:
            base.update(date_first=ev["date"], date_last=ev["date"])
        if not ev["scan"]:
            rows.append(dict(base, comet="", return_n="", classification="UNMATCHED", n_obs_total=0,
                             notes=ev["notes"])); continue
        evrows = []; raw[ev["id"]] = {}
        nobs = len(ev["obs"])
        for cand in cands:
            r = scan_event(ev, cand, refine=not a.no_refine)
            if r is None:
                continue
            raw[ev["id"]][f"{cand['name']}|{cand['n']}"] = {k: v for k, v in r.items() if k != "sols"} | (
                {"sols": r["sols"][:3]} if r.get("fit") else {})
            if not r["fit"]:
                continue
            s = r["sols"][0]
            c = cand["comet"]
            dur, mpk = duration_estimate(c, s["T_best"], min(jds))
            if cand["win_days"]:
                wf = r["fit_days"] / cand["win_days"]
            else:
                wf = r["fit_days"] / max(r["scanned_days"], 1)
            Tr = f"{fmt(min(x['T_lo'] for x in r['sols']))}..{fmt(max(x['T_hi'] for x in r['sols']))} ({len(r['sols'])} interval(s), {r['fit_days']:.1f} d)"
            failed = [alts[0].label for alts, ok in zip(ev["obs"], s["ok"]) if not ok]
            note = (f"m at obs {','.join(f'{m:.1f}' for m in s['mags'])}; elong {','.join(f'{e:.0f}' for e in s['elong'])}; "
                    f"pred RA/Dec {'; '.join(f'{ra:.0f}/{de:+.0f}' for ra, de in zip(s['ra'], s['dec']))}; "
                    f"model visible (m<=4) ~{dur:.0f} d (record {ev['dur'] or '?'} d); "
                    f"{'failed: ' + ', '.join(failed) + '; ' if failed else ''}"
                    f"frac of scanned T fitting {r['fit_days'] / max(r['scanned_days'], 1):.3f}; naked-eye {cand['naked']}")
            if cand["Tn"]:
                note += f"; T_nbody {fmt(cand['Tn'])}"
            evrows.append(dict(base, comet=cand["name"], return_n=cand["n"], T_best=astro.fmt_jd(s["T_best"], True).strip(),
                               T_range_fit=Tr, n_obs_ok=s["n_ok"], n_obs_total=nobs, window_fraction=f"{wf:.4f}",
                               peak_mag=f"{mpk:.1f}", classification="", notes=note + (" || " + ev["notes"] if ev["notes"] else "")))
        if not evrows:
            rows.append(dict(base, comet="", return_n="", n_obs_total=nobs, classification="UNMATCHED",
                             notes="no orbit in set satisfies the positions within +-1 yr || " + ev["notes"]))
        rows.extend(evrows)
        print(f"{ev['id']}: {len(evrows)} fits  [{time.time() - t0:.0f}s]", flush=True)
    suffix = "" if not a.only else "_partial"
    with open(OUT_CSV.replace(".csv", suffix + "_unclassified.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS); w.writeheader(); w.writerows(rows)
    json.dump(raw, open(RAW_JSON.replace(".json", suffix + ".json"), "w"), default=float)
    print(f"done in {time.time() - t0:.0f}s, {len(rows)} rows")

if __name__ == "__main__":
    main()
