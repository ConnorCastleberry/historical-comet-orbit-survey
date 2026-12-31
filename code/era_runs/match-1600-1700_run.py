"""Match 1600-1700 AD records against the orbit set (see ../MATCH_SPEC.md).

Run from /mnt/project-files/comets/orbits/code (needs match.py etc. on path):
    nice python3 /mnt/project-files/comets/matches/code/match-1600-1700_run.py
Writes ../match-1600-1700.csv and prints a log to stdout.
"""
import sys, os, csv, json, math, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np
import match, astro, mansions
from match import Observation

ORB = '/mnt/project-files/comets/orbits/'
OUTCSV = '/mnt/project-files/comets/matches/match-1600-1700.csv'
NBJSON = '/mnt/project-files/comets/matches/code/match-1600-1700_nbody.json'
DU = mansions.DU
KOR = dict(lat=37.57, lon=126.98)     # Hanyang (Seoul) observatory
CHN = dict(lat=39.9, lon=116.4)       # Beijing
IND = dict(lat=23.6, lon=77.0)        # Jahangir's camp (Malwa/Ramgarh), approx.
PER = dict(lat=36.3, lon=50.0)        # Qazvin
VN = dict(lat=21.03, lon=105.85)        # Thang Long (Hanoi)
MOS = dict(lat=55.75, lon=37.6)        # Moscow
NOMAG = 99.0                          # magnitude handled as a score, not a hard filter


def O(date, **kw):
    kw.setdefault('mag_limit', NOMAG)
    loc = kw.pop('loc', KOR)
    for k, v in loc.items():
        kw.setdefault(k, v)
    return Observation(date=date, **kw)


def npd(n, tol=3.0):
    d = 90.0 - n * DU
    return (d - tol, d + tol)


def J(ra, dec, r, **kw):
    """Custom star/asterism region in J2000."""
    return dict(ra=ra, dec=dec, radius=r, frame='j2000', **kw)


# ---------------------------------------------------------------- events
# each: id, record_ids, cultures, lit (comet name or None), obs list, min_ok, positional(bool), note
EV = []
def ev(eid, rids, cultures, obs, min_ok=None, lit=None, positional=True, note=''):
    EV.append(dict(id=eid, rids=rids, cultures=cultures, obs=obs, min_ok=min_ok, lit=lit,
                   positional=positional, note=note))

ev('E1601', ['korea-japan-374'], 'Korea',
   [O('1601-12-20', label='12-20 comet (no position)', lat=35.1, lon=128.7)], positional=False,
   note='provincial report, no position')
ev('E1607', ['korea-japan-379', 'cn-ming-099', 'korea-japan-380', 'korea-japan-381', 'korea-japan-382', 'cn-ming-100'],
   'Korea;China',
   [O('1607-09-14', asterism='三台', asterism_slop=12, date_tol_days=7, date_step=1, label='7th month (summary dated 7/1; m7 ends 09-20) 三台->pole->郎位 (Kor)'),
    O('1607-09-21', mansion='井', label='09-21 東井 (Ming)', loc=CHN),
    O('1607-09-29', sky='dusk_west', label='09-29 NW dusk (Kor)'),
    O('1607-10-04', local_hour=20, label='10-04 天市 W wall (Kor)', **J(240, 5, 16)),
    O('1607-10-12', mansion='房', du=5, du_tol=6, label='10-12 房->心 (Ming)', loc=CHN),
    O('1607-10-24', local_hour=20, label='10-24 天市 W wall 1st star (Kor; wall region, star ambiguous)', **J(240, 5, 16)),
    O('1607-10-26', sky='dawn_east', label='10-26 east (Manchu)', loc=CHN)],
   min_ok=5, lit='1P/Halley')
ev('E1609', ['cn-ming-101'], 'China',
   [O('1609-07-02', sky='dusk_west', date_tol_days=183, date_step=3, label='1609 SW (year only)', loc=CHN)],
   positional=False, note='year only; "SW" taken as evening-west sky; essentially unconstrained')
ev('E1618a', ['korea-japan-383', 'korea-japan-384', 'korea-japan-385'], 'Korea',
   [O('1618-08-28', local_hour=4, label='08-28 below 中台 5th watch', **J(155, 42, 3), ),
    O('1618-08-30', sky='dawn_east', label='08-30 NE dawn'),
    O('1618-08-31', asterism='軒轅', local_hour=3, label='08-31 E side of 軒轅')],
   min_ok=2, note='C/1618 Q1 (no orbit in set)')
ev('E1618b', ['india-tibet-008', 'persian-ottoman-other-003',
              'india-tibet-010', 'india-tibet-011'], 'India;Persia;England',
   [O('1618-11-10', sky='dawn_east', label='11-10 spear E before dawn (Jahangir)', loc=IND),
    O('1618-11-19', ra_range=(178, 212), dec_range=(-25, 5), date_tol_days=4, local_hour=5,
      label='~11-19 east in Libra (Qazvin)', loc=PER)],
   min_ok=2, note='C/1618 V1 (no orbit in set)')
ev('E1618c', ['korea-japan-386', 'korea-japan-387', 'cn-ming-102', 'cn-ming-103', 'korea-japan-388', 'india-tibet-009',
              'persian-ottoman-other-004', 'rus-slavic-047', 'rus-slavic-048', 'vietnam-051', 'vietnam-052', 'vietnam-053', 'cn-ming-104', 'korea-japan-389',
              'korea-japan-390', 'korea-japan-391', 'korea-japan-392', 'korea-japan-393', 'korea-japan-394',
              'korea-japan-395', 'korea-japan-396', 'korea-japan-397', 'korea-japan-398'],
   'Korea;China;India;Persia;Rus;Vietnam',
   [O('1618-11-26', mansion='氐', local_hour=5, label='11-26 出氐 (Ming)', loc=CHN),
    O('1618-11-26', ra_range=(212, 232), dec_range=(-30, 0), local_hour=5, label='11-26 mid-Scorpio (Persia)', loc=PER),
    O('1618-11-27', mansion='軫', du=12, dec_range=npd(124, 4), local_hour=2, label='11-27 root 軫12 NPD124 (Kor)'),
    O('1618-12-02', mansion='氐', du=2, dec_range=npd(88), local_hour=4, label='12-02 氐2 NPD88 (Kor)'),
    O('1618-12-12', asterism='北斗', asterism_slop=6, local_hour=2, label='12-12 near 北斗/文昌 (Kor)'),
    O('1618-12-17', asterism='魁', asterism_slop=6, local_hour=3, label='12-17 rays through 斗魁 (Kor)'),
    O('1619-01-04', asterism='紫宮', label='01-04 above 天床 (Kor)')],
   min_ok=5, note='C/1618 W1 (no orbit in set); 11-15/16 tail-only bands included in group')
ev('E1619a', ['cn-ming-105'], 'China',
   [O('1619-01-26', sky='dawn_east', date_tol_days=20, date_step=2, label='~01-26 mottled white star E dawn', loc=CHN)],
   positional=False, note='ganzhi off by ~20 d; possibly tail end of C/1618 W1')
ev('E1619b', ['cn-ming-106'], 'China',
   [O('1619-03-13', sky='dawn_east', date_tol_days=4, label='~03-13 broom SE', loc=CHN)],
   positional=False, note='direction only')
ev('E1621', ['cn-ming-107'], 'China',
   [O('1621-05-22', sky='dawn_east', label='05-22 red star E', loc=CHN)], positional=False,
   note='"red star", low confidence comet')
ev('E1636', ['cn-ming-108'], 'China',
   [O('1637-01-01', date_tol_days=45, date_step=5, label='winter 1636 天狗', loc=CHN)], positional=False,
   note='tiangou = bolide most likely')
ev('E1638', ['cn-ming-109'], 'China',
   [O('1638-12-31', date_tol_days=45, date_step=5, label='winter 1638 彗', loc=CHN)], positional=False)
ev('E1639', ['cn-ming-110', 'korea-japan-399', 'cn-ming-111'], 'China;Korea',
   [O('1639-10-26', label='10-26 above left foot of 參 (Kor)', **J(81, -6, 7))],
   note='Ming "field of Shen" is fenye; only the Korean position is used')
ev('E1640', ['cn-ming-112'], 'China',
   [O('1640-12-21', date_tol_days=22, date_step=2, label='~12-21 彗 (no position)', loc=CHN)], positional=False)
ev('E1652', ['cn-ming-113', 'india-tibet-016'], 'China;India',
   [O('1652-12-22', label='12-22 in 參 (Orion)', loc=CHN, **J(84, -1, 9)),
    O('1652-12-29', asterism='畢', date_tol_days=6, label='later: NW into 畢', loc=CHN)],
   note='C/1652 Y1 (no orbit in set)')
ev('E1661', ['korea-japan-400', 'korea-japan-401', 'korea-japan-402', 'korea-japan-403', 'korea-japan-404', 'korea-japan-405'],
   'Korea',
   [O('1661-02-04', asterism='河鼓', asterism_slop=6, sky='dawn_east', label='02-04 牛 du, between 河鼓/敗瓜, E dawn'),
    O('1661-02-08', asterism='河鼓', asterism_slop=5, local_hour=4, label='02-08 nearer 河鼓'),
    O('1661-02-09', mansion='牛', ra_slop=8, dec_range=npd(84), local_hour=4, label='02-09 牛 below 河鼓 NPD84'),
    O('1661-02-10', mansion='牛', ra_slop=8, dec_range=npd(83), local_hour=4, label='02-10 NPD83'),
    O('1661-02-11', mansion='牛', ra_slop=8, dec_range=npd(82), local_hour=4, label='02-11 NPD82')],
   min_ok=4, lit='153P/Ikeya-Zhang', note='calibration case')
ev('E1664', ['cn-ming-114'] + [f'korea-japan-{i}' for i in range(406, 431)] + ['rus-slavic-049', 'rus-slavic-050', 'vietnam-056'], 'China;Korea;Rus;Vietnam',
   [O('1664-11-18', mansion='軫', sky='dawn_east', label='11-18 軫 E (Qing)', loc=CHN),
    O('1664-11-27', mansion='軫', du=4, dec_range=npd(106), local_hour=4, label='11-27 軫4 NPD106'),
    O('1664-12-17', mansion='翼', du=11, local_hour=4, label='12-17 翼11'),
    O('1664-12-25', mansion='張', du=1, label='12-25 張1'),
    O('1664-12-28', asterism='弧矢', label='12-28 in 弧'),
    O('1664-12-29', asterism='軍市', label='12-29 E of 軍市'),
    O('1664-12-31', asterism='九斿', label='12-31 above 九斿'),
    O('1665-01-01', asterism='天苑', label='01-01 E of 天苑'),
    O('1665-01-03', asterism='天囷', label='01-03 E of 天囷'),
    O('1665-01-16', mansion='婁', label='01-16 婁 du'),
    O('1665-02-02', mansion='奎', label='02-02 in 奎')],
   min_ok=9, note='C/1664 W1 (no orbit in set)')
ev('E1665', ['korea-japan-431', 'cn-ming-115', 'korea-japan-432', 'korea-japan-433', 'korea-japan-434',
             'korea-japan-435', 'korea-japan-436', 'korea-japan-437'], 'Korea;China',
   [O('1665-03-28', mansion='女', sky='dawn_east', label='03-28 女 SE (Qing)', loc=CHN),
    O('1665-04-06', mansion='危', du=3, local_hour=4, label='04-06 危3'),
    O('1665-04-09', mansion='室', du=6, local_hour=4, label='04-09 室6'),
    O('1665-04-10', mansion='室', du=8, local_hour=4, label='04-10 室8'),
    O('1665-04-14', mansion='奎', du=0, local_hour=4, label='04-14 奎0')],
   min_ok=4, note='C/1665 F1 (no orbit in set)')
ev('E1668', ['cn-ming-116', 'korea-japan-438', 'korea-japan-439', 'korea-japan-440', 'korea-japan-441', 'korea-japan-442', 'vietnam-057'],
   'China;Korea;Vietnam',
   [O('1668-03-07', ra_range=(320, 60), dec_range=(-85, -15), min_elong=5, label='03-07 white light SW, head below horizon (Qing)', loc=CHN),
    O('1668-03-13', ra_range=(320, 60), dec_range=(-85, -15), min_elong=5, label='03-13 tail over 天苑 toward 參 (Kor)')],
   note='tail-only; head inferred SW of Eridanus, south of dec -15; C/1668 E1 Kreutz (no orbit in set); 12P tested (Park & Chae link)')
ev('E1673', ['cn-ming-117'], 'China',
   [O('1673-03-10', mansion='婁', date_tol_days=8, date_step=1, label='~03-10 婁, tail E', loc=CHN)],
   note='ganzhi off by 8 d')
ev('E1676', ['cn-ming-118'], 'China',
   [O('1676-02-18', asterism='天苑', asterism_slop=6, label='02-18 NE of 天苑', loc=CHN)])
ev('E1677', ['cn-ming-119', 'korea-japan-443', 'korea-japan-444'], 'China;Korea',
   [O('1677-04-28', mansion='婁', sky='dawn_east', label='04-28 婁 NE (Qing)', loc=CHN),
    O('1677-04-30', mansion='奎', local_hour=4, label='04-30 below 奎 (Kor)'),
    O('1677-05-03', mansion='婁', local_hour=4, label='05-03 婁 du NE (Kor)')],
   min_ok=2, note='C/1677 H1 (no orbit in set)')
ev('E1680', ['cn-ming-120'] + [f'korea-japan-{i}' for i in range(445, 456)] + ['rus-slavic-052', 'rus-slavic-053', 'vietnam-059'], 'China;Korea;Rus;Vietnam',
   [O('1680-11-22', local_hour=5, label='11-22 outside W wall 太微', **J(174, 5, 6)),
    O('1680-11-23', local_hour=5, label='11-23 at 右執法 (Qing)', loc=CHN, **J(177.7, 1.8, 3)),
    O('1680-11-24', local_hour=5, label='11-24 E of 端門', **J(182, 0.5, 3)),
    O('1680-11-25', local_hour=5, label='11-25 below 左執法', **J(185, -2, 4)),
    O('1680-11-26', local_hour=5, label='11-26 below E wall 2nd star', **J(190.4, -3, 4)),
    O('1680-11-28', local_hour=5, label='11-28 above 右角', **J(201.3, -9, 4)),
    O('1680-11-30', local_hour=5, label='11-30 E of 左角', **J(206, -1, 4)),
    O('1680-12-01', local_hour=5, label='12-01 above 折威', **J(219, -12, 6)),
    O('1680-12-02', local_hour=5, label='12-02 E of 折威', **J(224, -14, 6)),
    O('1680-12-05', mansion='氐', local_hour=5, label='12-05 below 氐'),
    O('1681-01-20', mansion='奎', label='01-20 in 奎')],
   min_ok=9, note='C/1680 V1 (no orbit in set)')
ev('E1682', ['korea-japan-456', 'korea-japan-457', 'cn-ming-121', 'korea-japan-458', 'vietnam-061', 'vietnam-062', 'rus-slavic-055', 'persian-ottoman-other-019'], 'Korea;China;Vietnam;Rus;Ottoman',
   [O('1682-08-24', asterism='北河', asterism_slop=12, sky='dawn_east', label='08-24 NE above 北河 (Kor)'),
    O('1682-08-25', local_hour=4, label='08-25 S of upper 三台 (Kor)', **J(136, 46, 12)),
    O('1682-08-26', asterism='北河', asterism_slop=12, local_hour=4, label='08-26 N of 北河 (Qing)', loc=CHN),
    O('1682-09-04', mansion='翼', ra_slop=8, label='09-04 軫翼 (Viet)', loc=VN),
    O('1682-09-19', mansion='角', du=9, du_tol=3, label='09-19 角9 (Kor)')],
   min_ok=3, lit='1P/Halley')
ev('E1683', ['cn-ming-122', 'vietnam-063'], 'China;Vietnam',
   [O('1683-08-02', asterism='五車', asterism_slop=10, local_hour=3, label='08-02 N of 五車, E of 八穀', loc=CHN),
    O('1683-08-20', asterism='五車', local_hour=3, label='08-20 entered 五車', loc=CHN)],
   note='C/1683 O1 (no orbit in set)')
ev('E1684', ['cn-ming-123'], 'China',
   [O('1684-07-01', mansion='軫', dec_range=(-5, 25), label='07-01 太微, 軫 du', loc=CHN),
    O('1684-07-02', asterism='攝提', asterism_slop=6, label='07-02 below 右攝提', loc=CHN)],
   min_ok=1, note='C/1684 N1 (no orbit in set); the two positions are mutually odd (4 du/day)')
ev('E1686', ['cn-ming-124'], 'China',
   [O('1686-08-26', sky='dawn_east', label='08-26 E near horizon', loc=CHN),
    O('1686-09-02', mansion='柳', local_hour=4, label='09-02 柳', loc=CHN),
    O('1686-09-07', mansion='星', local_hour=4, label='09-07 星', loc=CHN)],
   min_ok=2, note='C/1686 R1 (no orbit in set)')
ev('E1688', ['cn-ming-125'], 'China', [O('1688-11-02', mansion='奎', label='11-02 奎, 3 nights', loc=CHN)])
ev('E1689', ['korea-japan-459', 'india-tibet-017', 'vietnam-065'], 'Korea;India;Vietnam',
   [O('1689-12-16', label='12-16 said to be comet'), O('1689-12-08', mansion='翼', ra_slop=8, label='12-08 翼軫 (Viet)', loc=VN)],
   min_ok=1, note='probably C/1689 X1 (no orbit in set); only the Vietnamese 翼軫 is positional')
ev('E1690', ['cn-ming-126'], 'China',
   [O('1690-08-24', mansion='箕', date_tol_days=10, date_step=1, label='~08-24 箕, 2 nights', loc=CHN)],
   note='ganzhi off by 10 d')
ev('E1695', ['korea-japan-460', 'korea-japan-461', 'india-tibet-018'], 'Korea;India',
   [O('1695-11-03', sky='dawn_east', label='11-03 E'),
    O('1695-11-04', mansion='軫', dec_range=(-70, -12), local_hour=5, label='11-04 head below 軫, tail via 右轄/翼')],
   note='C/1695 U1 (suspected Kreutz, no orbit in set)')

# ---- added in resumed run 2026-12-15: records added after the first run (Vietnamese, Rus) -> new events
ev('E1617RU', ['rus-slavic-046'], 'Rus', [O('1617-03-15', date_tol_days=25, date_step=3, label='Lent 1617 evening star with spear', loc=MOS)],
   positional=False, note='season; directions contradictory')
ev('E1618VN', ['vietnam-050'], 'Vietnam', [O('1618-05-18', sky='dusk_west', date_tol_days=4, label='05-18..22 SW/W', loc=VN)],
   positional=False, note='direction only')
ev('E1651VN', ['vietnam-054'], 'Vietnam', [O('1651-04-01', sky='dawn_east', date_tol_days=45, date_step=3, label='spring 1651 E', loc=VN)],
   positional=False, note='season only')
ev('E1653VN', ['vietnam-055'], 'Vietnam', [O('1653-03-15', sky='dawn_east', date_tol_days=15, date_step=2, label='1653 m2 E', loc=VN)],
   positional=False, note='direction only; tail end of C/1652 Y1 unlikely (Y1 faded Jan 1653)')
ev('E1676VN', ['vietnam-058'], 'Vietnam', [O('1676-08-23', sky='dawn_east', date_tol_days=15, date_step=2, label='1676 m7 NE', loc=VN)],
   positional=False, note='direction only; ganzhi not in month')
ev('E1678RU', ['rus-slavic-051'], 'Rus', [O('1678-01-15', date_tol_days=45, date_step=3, label='winter 1678 comet', loc=MOS)],
   positional=False, note='season only')
ev('E1681VN', ['vietnam-060'], 'Vietnam', [O('1681-04-03', mansion='軫', date_tol_days=15, date_step=2, label='1681 m2 軫', loc=VN)],
   note='lunar m2 = 1681-03-20..04-17; possibly late C/1680 V1 (no orbit in set)')
ev('E1681RU', ['rus-slavic-054'], 'Rus', [O('1681-12-23', date_tol_days=3, label='Dec 1681 pillar', loc=MOS)],
   positional=False, note='"pillar" may be tail or atmospheric')
ev('E1683VN', ['vietnam-064'], 'Vietnam', [O('1683-12-28', sky='dawn_east', label='12-28 SE qixing', loc=VN)],
   positional=False, note='direction only')
ev('E1695VN', ['vietnam-066'], 'Vietnam', [O('1695-08-27', sky='dawn_east', label='08-27 E', loc=VN)],
   positional=False, note='direction only; 2 months before C/1695 U1')
ev('E1697RU', ['rus-slavic-056'], 'Rus', [O('1697-11-14', label='11-14 S tailed star', loc=MOS)],
   positional=False, note='direction only')
# excluded (not comets): SN 1604
EXCLUDED = {'X1604': ['cn-ming-098', 'korea-japan-375', 'korea-japan-376', 'korea-japan-377', 'korea-japan-378']}


# ---------------------------------------------------------------- candidates
def yr(s):
    s = s.strip(); neg = s.startswith('-'); p = s.lstrip('+-').split('-')
    y = int(p[0]) * (-1 if neg else 1)
    return astro.jd_from_calendar(y, int(p[1]), float(p[2]))


def candidates():
    el = {r['name']: r for r in csv.DictReader(open(ORB + 'elements.csv', encoding='utf-8'))}
    out = []
    for r in csv.DictReader(open(ORB + 'predicted_returns.csv', encoding='utf-8')):
        if not r['win_3sig_lo'] or not r['T_nbody_jd']:
            continue
        lo, hi = yr(r['win_3sig_lo']), yr(r['win_3sig_hi'])
        if hi < astro.jd_from_calendar(1598, 1, 1) or lo > astro.jd_from_calendar(1702, 12, 31):
            continue
        c = match.load_comet(r['name'])
        if r['nbody_q']:   # N-body osculating orientation for that return (= comet_for_return)
            c.update(q=float(r['nbody_q']), i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
        out.append(dict(comet=c, n=int(r['n_back']), lo=lo, hi=hi, Tn=float(r['T_nbody_jd']),
                        M1src=r['M1_source'], naked=r['naked_eye']))
    nb = json.load(open(NBJSON))
    nmap = {'1P/Halley|1607-10-27': 5, '1P/Halley|1682-09-15': 4, '55P/Tempel-Tuttle|1699-10-01': 9,
            '12P/Pons-Brooks|1670-06-01': 5}
    for key, n in nmap.items():
        d = nb[key]; c = match.load_comet(d['name'])
        c.update(q=d['q'], e=d['e'], i=d['i'], om=d['om'], w=d['w'])
        P = c['per_y'] * 365.25
        half = 0.005 * n * P + 0.5 * 365.25     # +-0.5% n P (NG + model) + 0.5 yr margin
        out.append(dict(comet=c, n=n, lo=d['T_nbody'] - half, hi=d['T_nbody'] + half, Tn=d['T_nbody'],
                        M1src='literature_approx', naked=''))
    return out


def scan_event(e, cand, log):
    jds = [o.jd_ut() for o in e['obs']]
    first, last = min(jds), max(jds)
    lo = max(cand['lo'], first - 365.25); hi = min(cand['hi'], last + 365.25)
    if lo >= hi:
        return None
    c = cand['comet']; n = len(e['obs'])
    mo = e['min_ok'] or n
    coarse = match.scan(c, e['obs'], lo, hi, step=2.0, min_ok=max(1, mo - 1))
    if not coarse['n_solutions']:
        return dict(fit=False, best_any=coarse['best_any_T'], sep=coarse['best_any_sep'])
    # refine hits at 0.25 d
    grid = []
    for s in coarse['solutions'] if coarse['n_solutions'] <= 20 else []:
        grid.append(np.arange(s['T_start'] - 6, s['T_end'] + 6, 0.25))
    if coarse['n_solutions'] > 20:   # many intervals: refine the whole mask
        Tm = coarse['T'][coarse['mask']]
        grid = [np.arange(t - 2, t + 2, 0.25) for t in Tm]
    g = np.unique(np.concatenate(grid))
    fine = match.scan(c, e['obs'], T_grid=g, min_ok=mo, max_solutions=200)
    if not fine['n_solutions']:
        return dict(fit=False, best_any=fine['best_any_T'], sep=fine['best_any_sep'], near=True)
    ok_days = fine['mask'].sum() * 0.25
    best = fine['solutions'][0]
    mags = [o['mag'] for o in best['obs']]
    return dict(fit=True, best=best, sols=fine['solutions'], ok_days=ok_days,
                wfrac=ok_days / (cand['hi'] - cand['lo']), sfrac=ok_days / (hi - lo),
                Trange=(min(s['T_start'] for s in fine['solutions']), max(s['T_end'] for s in fine['solutions'])),
                peak=min(mags), mags=mags, scanned=(lo, hi))


def main():
    t0 = time.time()
    C = candidates()
    print(f"{len(C)} candidate returns overlap 1598-1702")
    for x in C:
        print(f"  {x['comet']['name']} n={x['n']} T_nbody={astro.fmt_jd(x['Tn'])} window {astro.fmt_jd(x['lo'])}..{astro.fmt_jd(x['hi'])} M1={x['comet']['M1']} ({x['M1src']})")
    rows = []
    for e in EV:
        jds = [o.jd_ut() for o in e['obs']]
        dfirst, dlast = astro.fmt_jd(min(jds)), astro.fmt_jd(max(jds))
        print(f"\n=== {e['id']} {dfirst}..{dlast} records {','.join(e['rids'])}  ({len(e['obs'])} obs, min_ok {e['min_ok'] or len(e['obs'])})")
        fits = []
        for cand in C:
            r = scan_event(e, cand, None)
            if r is None:
                continue
            name = cand['comet']['name']
            if not r['fit']:
                if name == e['lit']:
                    print(f"  {name}: NO FIT; least-mismatch T {astro.fmt_jd(r['best_any'], True)} sum sep {r['sep']:.1f}")
                continue
            b = r['best']
            faint = r['peak'] > 5.0
            print(f"  {name} n={cand['n']}: FIT T_best {b['T_best_str']} T-range {astro.fmt_jd(r['Trange'][0])}..{astro.fmt_jd(r['Trange'][1])} "
                  f"ok {b['n_ok']}/{len(e['obs'])} ok_days {r['ok_days']:.1f} wfrac {r['wfrac']:.4f} sfrac {r['sfrac']:.3f} peak m {r['peak']:.1f}"
                  + (f" failed {b['failed']}" if b['failed'] else ''))
            if name in (e['lit'] or '') or name.startswith('1P') or name.startswith('153P') or name.startswith('12P'):
                for o in b['obs']:
                    m = o['mansion']
                    print(f"      {o['label']}: RA {o['ra_date']:.1f} Dec {o['dec_date']:+.1f} [{m[0]}+{m[1]:.1f}] m {o['mag']:.1f} el {o['elong']:.0f} D {o['delta']:.2f}")
            fits.append((cand, r, faint))
        # classification
        out_any = False
        for cand, r, faint in fits:
            name = cand['comet']['name']; b = r['best']
            if e['lit'] and name == e['lit']:
                cls = 'KNOWN-CONFIRMED'; ref = 'records/literature_known_ids.csv'
            elif not e['positional']:
                continue   # visibility-only events: no claim (listed in log)
            elif faint:
                continue   # position fits but predicted too faint (listed in log)
            else:
                cls = 'NEW-CANDIDATE'; ref = ''
            notes = [e['note']] if e['note'] else []
            notes.append(f"M1={cand['comet']['M1']} ({cand['M1src']}); scanned {astro.fmt_jd(r['scanned'][0])}..{astro.fmt_jd(r['scanned'][1])}, fraction of scanned T that fits {r['sfrac']:.3f}; {r['ok_days']:.1f} d of T fit")
            if b['failed']:
                notes.append('failed: ' + '; '.join(b['failed']))
            rows.append(dict(event_id=e['id'], record_ids=';'.join(e['rids']), date_first=dfirst, date_last=dlast,
                             cultures=e['cultures'], positions_used=' | '.join(o.label for o in e['obs']),
                             comet=name, return_n=cand['n'], T_best=b['T_best_str'],
                             T_range_fit=f"{astro.fmt_jd(r['Trange'][0])}..{astro.fmt_jd(r['Trange'][1])}",
                             n_obs_ok=b['n_ok'], n_obs_total=len(e['obs']), window_fraction=f"{r['wfrac']:.5f}",
                             peak_mag=f"{r['peak']:.1f}", classification=cls, literature_ref=ref, notes=' ; '.join(notes)))
            out_any = True
        if e['lit'] and not any(c['comet']['name'] == e['lit'] for c, _, _ in fits):
            rows.append(dict(event_id=e['id'], record_ids=';'.join(e['rids']), date_first=dfirst, date_last=dlast,
                             cultures=e['cultures'], positions_used=' | '.join(o.label for o in e['obs']),
                             comet=e['lit'], return_n='', T_best='', T_range_fit='', n_obs_ok='', n_obs_total=len(e['obs']),
                             window_fraction='', peak_mag='', classification='KNOWN-CONTRADICTED',
                             literature_ref='records/literature_known_ids.csv', notes=e['note']))
            out_any = True
        if not out_any:
            permitted = sorted({c['comet']['name'] for c, r, f in fits})
            why = ('no positional constraint; ' if not e['positional'] else '') + \
                  (f"geometry permits (too faint or unconstrained): {', '.join(permitted)}" if permitted else 'no orbit in set fits')
            rows.append(dict(event_id=e['id'], record_ids=';'.join(e['rids']), date_first=dfirst, date_last=dlast,
                             cultures=e['cultures'], positions_used=' | '.join(o.label for o in e['obs']),
                             comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', n_obs_total=len(e['obs']),
                             window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref='',
                             notes=' ; '.join(x for x in [e['note'], why] if x)))
    cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
    with open(OUTCSV, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    print(f"\nwrote {len(rows)} rows; runtime {time.time()-t0:.0f}s")


if __name__ == '__main__':
    main()
