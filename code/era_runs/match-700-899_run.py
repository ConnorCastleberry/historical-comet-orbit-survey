"""Era 700-899 AD: match grouped record events against orbits (MATCH_SPEC.md).

Run from anywhere:  python3 match-700-899_run.py [--events E23,E47] [--quick]
Writes ../match-700-899.csv and appends details to /tmp/match-700-899_detail.txt
"""
import sys, os, csv, json, math, time, argparse
ORB = '/mnt/project-files/comets/orbits/code'
sys.path.insert(0, ORB)
import numpy as np
import astro, mansions
from match import Observation, scan, load_comet, evaluate_obs

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.dirname(HERE)
SLUG = 'match-700-899'

# observer sites
CN = dict(lat=34.3, lon=108.9)
KR = dict(lat=35.8, lon=129.2)
JP = dict(lat=35.0, lon=135.8)
BAG = dict(lat=33.3, lon=44.4)
ENG = dict(lat=55.0, lon=-1.5)
FRA = dict(lat=49.5, lon=5.0)
ITA = dict(lat=45.0, lon=10.0)


def jd(s):
    return astro.parse_date(s)


def O(date, site=CN, tol=0.0, step=None, **kw):
    if step is None:
        step = 1.0 if tol <= 20 else (3.0 if tol <= 60 else 6.0)
    return Observation(date=date, date_tol_days=tol, date_step=step, **site, **kw)


def M(date, m, du=None, du_tol=2.0, **kw):
    return O(date, mansion=m, du=du, du_tol=du_tol, label=kw.pop('label', f'{date} {m}{"" if du is None else du}'), **kw)


def A(date, a, **kw):
    return O(date, asterism=a, label=kw.pop('label', f'{date} {a}'), **kw)


def SPAN(date, m1, m2, dec_range=None, **kw):
    j = jd(date)
    lo = mansions.mansion_ra_range(m1, j)[0]
    hi = mansions.mansion_ra_range(m2, j)[1]
    while hi < lo:
        hi += 360
    return O(date, ra_range=(lo, hi),
             dec_range=dec_range, label=kw.pop('label', f'{date} {m1}-{m2}'), **kw)


def RD(date, ra, dec, radius, **kw):
    return O(date, ra=ra, dec=dec, radius=radius, frame='j2000', label=kw.pop('label', f'{date} RA{ra} Dec{dec}'), **kw)


def V(date, sky=None, **kw):
    """visibility only (no position): optional dawn/dusk direction"""
    return O(date, sky=sky, label=kw.pop('label', f'{date} vis {sky or ""}'), **kw)


# ---------------------------------------------------------------------------
# Events. level: A = >=2 dated positions, B = 1 position, C = direction only, D = nothing
EVENTS = [
 dict(id='E700', recs='korea-japan-050', d0='0700-06', d1='', cult='Korean', lvl='D', pos='comet entered the Moon (month only)',
      obs=[V('700-06-15', tol=15, site=KR)]),
 dict(id='E701', recs='korea-japan-051', d0='0701-03', d1='', cult='Korean', lvl='D', pos='comet entered the Moon (month only)',
      obs=[V('701-03-15', tol=15, site=KR)]),
 dict(id='E707', recs='cn-tang-022', d0='0707-11-16', d1='0707-12-18', cult='Chinese', lvl='C', pos='west (dusk)',
      obs=[V('707-11-16', sky='dusk_west'), V('707-12-10', tol=8, label='still visible ~32 d', mag_limit=5.0)]),
 dict(id='E708', recs='cn-tang-023', d0='0708-07-28', d1='', cult='Chinese', lvl='B', pos='between 胃 and 昴',
      obs=[SPAN('708-07-28', '胃', '昴')]),
 dict(id='E709', recs='cn-tang-024', d0='0709-09-16', d1='', cult='Chinese', lvl='B', pos='紫宮',
      obs=[A('709-09-16', '紫宮')]),
 dict(id='E712', recs='cn-tang-025;cn-tang-026', d0='0712-07', d1='0712-08-10', cult='Chinese', lvl='A',
      pos='軒轅 (lunar m6) -> 太微 (08-10) -> 大角', min_ok=2,
      obs=[A('712-07-22', '軒轅', tol=14), A('712-08-10', '太微'), A('712-08-22', '大角', tol=12)]),
 dict(id='E729', recs='west-071;west-072', d0='0729-01', d1='', cult='Anglo-Saxon (Bede)', lvl='C',
      pos='near Sun, morning E and evening W, Jan 729, ~2 weeks', min_ok=1,
      obs=[V('729-01-15', sky='dawn', tol=15, site=ENG), V('729-01-15', sky='dusk', tol=15, site=ENG)]),
 dict(id='E730', recs='cn-tang-027;cn-tang-028', d0='0730-06-30', d1='0730-07-09', cult='Chinese', lvl='A',
      pos='五車 (06-30) -> 昴-畢 (07-09)',
      obs=[A('730-06-30', '五車'), SPAN('730-07-09', '昴', '畢')]),
 dict(id='E738', recs='cn-tang-029', d0='0738-04-01', d1='0738-04-12', cult='Chinese', lvl='A',
      pos='紫微垣 (04-01) through 北斗魁 (+~5 d)',
      obs=[A('738-04-01', '紫宮'), A('738-04-06', '魁', tol=5)]),
 dict(id='E759', recs='korea-japan-052', d0='0759-04', d1='0759-09', cult='Korean', lvl='D',
      pos='none; visible spring to autumn', min_ok=1,
      obs=[V('759-04-15', tol=15, site=KR)]),
 dict(id='E760', recs='cn-tang-030;cn-tang-031;cn-tang-032;cn-tang-033', d0='0760-05-16', d1='0760-07', cult='Chinese', lvl='A',
      pos='dawn E 婁-胃 (05-16); dusk W (05-20, 06-09); end W of 右執法 β Vir (~07-07)', min_ok=3,
      lit=('1P/Halley', '760-05-20', 'Neuhauser et al. 2021; Yeomans & Kiang 1981'),
      obs=[SPAN('760-05-16', '婁', '胃', sky='dawn_east'), V('760-05-26', sky='dusk_west', tol=6, label='lunar m4i early: west'),
           V('760-06-09', sky='dusk_west'), RD('760-07-05', 177.7, 1.8, 8, tol=7, mag_limit=7.0, label='~07-05 W of 右執法 (fading, soft mag)')]),
 dict(id='E761', recs='korea-japan-053', d0='0761-05', d1='', cult='Korean', lvl='D', pos='none',
      obs=[V('761-05-15', tol=15, site=KR)]),
 dict(id='E767', recs='cn-tang-034', d0='0767-01-22', d1='0767-02-11', cult='Chinese', lvl='A',
      pos='匏瓜 (01-22) -> 宦者 (~RA255 Dec+17), 20 d',
      obs=[A('767-01-22', '匏瓜'), RD('767-02-06', 255, 17, 8, tol=8, label='~02-06 宦者')]),
 dict(id='E768', recs='korea-japan-054', d0='0768-03', d1='', cult='Korean', lvl='C', pos='NE (spring)',
      obs=[V('768-03-15', sky='dawn_east', tol=45, site=KR)]),
 dict(id='E770', recs='cn-tang-035;korea-japan-055', d0='0770-05-26', d1='0770-07-25', cult='Chinese;Korean', lvl='A',
      pos='五車 dawn (05-26); N of 五車 (KR 06-09); north (06-15); 八穀 (06-19); 三公 (07-09)', min_ok=4,
      known='C/770 K1 (no orbit in set)',
      obs=[A('770-05-26', '五車', sky='dawn'), A('770-06-09', '五車', site=KR, asterism_slop=8),
           O('770-06-15', dec_range=(45, 90), label='06-15 in the north'),
           RD('770-06-19', 100, 55, 8, label='06-19 八穀'), RD('770-07-09', 195, 47, 8, label='07-09 三公')]),
 dict(id='E773', recs='cn-tang-036', d0='0773-01-17', d1='', cult='Chinese', lvl='B', pos='below (S of) 參',
      obs=[M('773-01-17', '參', dec_range=(-45, -3))]),
 dict(id='E815', recs='cn-tang-037', d0='0815-04', d1='', cult='Chinese', lvl='B', pos='太微, tail to 軒轅',
      obs=[A('815-04-28', '太微', tol=15)]),
 dict(id='E817', recs='cn-tang-038;cn-tang-039;west-073', d0='0817-02-05', d1='0817-02-20', cult='Chinese;Frankish', lvl='A',
      pos='Auriga (Frankish, Feb); 畢 (02-17); S of 畢 to 參旗 (3 d)', min_ok=2, known='comet of 817 (no orbit)',
      obs=[A('817-02-08', '五車', tol=4, site=FRA), M('817-02-17', '畢'), RD('817-02-19', 72, 6, 6, label='02-19 參旗')]),
 dict(id='E821a', recs='cn-tang-040;cn-tang-041', d0='0821-02-27', d1='0821-03-07', cult='Chinese', lvl='A',
      pos='翼 (02-27) -> 太微西上將 (03-07)',
      obs=[M('821-02-27', '翼'), A('821-03-07', '太微')]),
 dict(id='E821b', recs='cn-tang-042', d0='0821-07', d1='', cult='Chinese', lvl='B', pos='昴, 10 d',
      obs=[M('821-07-15', '昴', tol=15)]),
 dict(id='E828', recs='cn-tang-043', d0='0828-09-03', d1='', cult='Chinese', lvl='B', pos='S of 右攝提 (ζ Boo)',
      obs=[RD('828-09-03', 220, 5, 9, label='09-03 S of 右攝提')]),
 dict(id='E829', recs='cn-tang-044', d0='0829-11', d1='', cult='Chinese', lvl='B', pos='水位 (guest star)',
      obs=[A('829-11-15', '水位', tol=15)]),
 dict(id='E834', recs='cn-tang-045;cn-tang-046', d0='0834-10-09', d1='0834-10-18', cult='Chinese', lvl='A',
      pos='太微 at 5th watch (10-09) moving NW past 郎位 (9 nights); east (10-18)', min_ok=2,
      obs=[A('834-10-09', '太微', sky='dawn_east'), A('834-10-17', '郎位', asterism_slop=5), V('834-10-18', sky='dawn_east')]),
 dict(id='E836', recs='korea-japan-056', d0='0836-07', d1='', cult='Korean', lvl='C', pos='east',
      obs=[V('836-07-15', sky='dawn_east', tol=15, site=KR)]),
 dict(id='E837', recs='cn-tang-047;cn-tang-048;west-074;west-075', d0='0837-03-22', d1='0837-04-28', cult='Chinese;Frankish;Arabic', lvl='A',
      pos='JTS daily log: 危0 dawn E, 危8, 虛3.5, 虛1.5, 女9, 女4, 斗10, 亢7, 張14, 張7', min_ok=7,
      lit=('1P/Halley', '837-02-28.27', 'Yeomans & Kiang 1981; Kronk 1999'),
      obs=[M('837-03-22', '危', 0, sky='dawn_east'), M('837-03-29', '危', 8), M('837-04-05', '虛', 3.5),
           M('837-04-06', '虛', 1.5), M('837-04-07', '女', 9), M('837-04-08', '女', 4), M('837-04-09', '斗', 10),
           M('837-04-11', '亢', 7), M('837-04-13', '張', 14), M('837-04-28', '張', 7, mag_limit=6.0)]),
 dict(id='E837b', recs='cn-tang-049', d0='0837-04-29', d1='0837-05-21', cult='Chinese', lvl='B', pos='below 東井 (guest star)',
      obs=[M('837-04-29', '井', dec_range=(-15, 18))]),
 dict(id='E837c', recs='cn-tang-050', d0='0837-05-03', d1='0837-06-17', cult='Chinese', lvl='B', pos='端門 of 太微 (guest star, 45 d)',
      obs=[RD('837-05-03', 181, 4, 6, label='05-03 端門')]),
 dict(id='E837d', recs='cn-tang-051', d0='0837-06-26', d1='', cult='Chinese', lvl='B', pos='南斗 beside 天籥 (guest star like bo)',
      obs=[RD('837-06-26', 268, -27, 7, label='06-26 南斗/天籥')]),
 dict(id='E837e', recs='cn-tang-052', d0='0837-09-09', d1='', cult='Chinese', lvl='B', pos='虛-危',
      obs=[SPAN('837-09-09', '虛', '危')]),
 dict(id='E838', recs='cn-tang-053;cn-tang-054;korea-japan-057', d0='0838-11-09', d1='0838-12-28', cult='Chinese;Korean', lvl='A',
      pos='軫 bowl at dawn ESE (11-09..11-12); E, 尾-箕 (11-21); Korea: W, rays E (Dec)', min_ok=2,
      obs=[M('838-11-11', '軫', sky='dawn_east', ra_slop=6), SPAN('838-11-21', '尾', '箕', label='11-21 尾-箕 (or tail)'),
           V('838-12-15', sky='dusk_west', tol=15, site=KR)]),
 dict(id='E839', recs='cn-tang-055;cn-tang-056', d0='0839-02-07', d1='0839-03-15', cult='Chinese', lvl='A',
      pos='W, 室14 (02-07); S of 室 (02-17); 壁奎婁胃; NW of 卷舌 (03-12)', min_ok=3,
      obs=[M('839-02-07', '室', 14, du_tol=3, sky='dusk_west'), M('839-02-17', '室'),
           SPAN('839-03-01', '奎', '胃', tol=7), A('839-03-12', '卷舌', asterism_slop=6)]),
 dict(id='E840a', recs='cn-tang-057', d0='0840-02-01', d1='', cult='Chinese', lvl='D', pos='Chiyou banner (no position)',
      obs=[V('840-02-01')]),
 dict(id='E840b', recs='cn-tang-058', d0='0840-03-20', d1='0840-04-09', cult='Chinese', lvl='B', pos='營室-東壁, 20 d',
      obs=[SPAN('840-03-20', '室', '壁')]),
 dict(id='E840c', recs='cn-tang-059', d0='0840-12-03', d1='', cult='Chinese', lvl='C', pos='east',
      obs=[V('840-12-03', sky='dawn_east')]),
 dict(id='E841a', recs='cn-tang-060', d0='0841-08', d1='', cult='Chinese', lvl='B', pos='羽林 = between 營室 and 東壁',
      obs=[SPAN('841-08-15', '室', '壁', tol=15, dec_range=(-25, 30))]),
 dict(id='E841b', recs='cn-tang-061;west-076', d0='0841-12-22', d1='0842-02-09', cult='Chinese;Frankish', lvl='A',
      pos='SW, 室0 near 北落師門 (12-22); into 紫宮 (~Jan); Frankish: up through Pisces, faded between Andromeda and Arcturus', min_ok=3,
      known='comet of 841 (no orbit)',
      obs=[M('841-12-22', '室', 0, du_tol=3, sky='dusk'), A('841-12-22', '北落師門', asterism_slop=10),
           RD('842-01-01', 10, 12, 15, tol=12, site=FRA, label='~Jan 1 Pisces (Nithard)'),
           A('842-01-25', '紫宮', tol=15, asterism_slop=8, mag_limit=5.0)]),
 dict(id='E842', recs='west-077', d0='0842-03', d1='', cult='Frankish', lvl='C', pos='west, Lent 842',
      obs=[V('842-03-10', sky='dusk_west', tol=20, site=FRA)]),
 dict(id='E852a', recs='west-078', d0='0851', d1='0852', cult='Arabic', lvl='C', pos='west at dusk, 5 nights (AH 237; text says NOT a comet)',
      obs=[V('852-01-01', sky='dusk_west', tol=178, step=4, site=BAG)]),
 dict(id='E852', recs='cn-tang-062;persian-ottoman-other-019', d0='0852-03', d1='0852-04', cult='Chinese;Arabic', lvl='B',
      pos='觜-參 (lunar m3 852); Arabic: west, tail to mid-heaven, Sun in Aries', min_ok=2,
      obs=[SPAN('852-04-20', '觜', '參', tol=15, ra_slop=6), V('852-04-01', sky='dusk_west', tol=15, site=BAG)]),
 dict(id='E857', recs='cn-tang-063', d0='0857-09-22', d1='', cult='Chinese', lvl='B', pos='房0',
      obs=[M('857-09-22', '房', 0, du_tol=3)]),
 dict(id='E858', recs='persian-ottoman-other-020', d0='0858-12', d1='0859-01', cult='Arabic', lvl='A',
      pos='sign Sagittarius -> toward Batn al-Hut (β And)', min_ok=2,
      obs=[O('858-12-15', ra_range=(236, 272), dec_range=(-35, -10), tol=20, site=BAG, label='Dec 858 Sagittarius (sign)'),
           RD('859-01-20', 17.4, 35.6, 15, tol=20, site=BAG, label='Jan 859 toward Batn al-Hut')]),
 dict(id='E864', recs='cn-tang-064;cn-tang-065', d0='0864-04-20', d1='0864-06-21', cult='Chinese', lvl='A',
      pos='婁 (04-20, ZZTJ/JTS) and NE dawn at 婁 (06-21, XTS); conflicting dates', min_ok=1,
      obs=[M('864-04-20', '婁'), M('864-06-21', '婁', sky='dawn_east')]),
 dict(id='E867', recs='korea-japan-058', d0='0867-12', d1='', cult='Korean', lvl='D', pos='guest star near Venus (position not modelled)',
      obs=[V('867-12-15', tol=15, site=KR)]),
 dict(id='E868a', recs='cn-tang-066', d0='0868-02', d1='', cult='Chinese', lvl='B', pos='婁-胃',
      obs=[SPAN('868-02-15', '婁', '胃', tol=15)]),
 dict(id='E868b', recs='cn-tang-067', d0='0868-11-25', d1='', cult='Chinese', lvl='D', pos='evil star like silk spanning sky, turned into cloud (likely not a comet)',
      obs=[V('868-11-25')]),
 dict(id='E869a', recs='west-079', d0='0869-02-15', d1='', cult='Frankish', lvl='C', pos='north-west evening',
      obs=[V('869-02-15', sky='dusk_west', site=FRA)]),
 dict(id='E869b', recs='cn-tang-068', d0='0869-09', d1='', cult='Chinese', lvl='B', pos='大陵, tail NE',
      obs=[A('869-09-15', '大陵', tol=15)]),
 dict(id='E872', recs='cn-tang-069', d0='0872-10', d1='', cult='Chinese', lvl='D', pos='Chiyou banner (no position)',
      obs=[V('872-10-15', tol=15)]),
 dict(id='E875a', recs='korea-japan-059', d0='0875-03', d1='', cult='Korean', lvl='C', pos='east, 20 d',
      obs=[V('875-03-15', sky='dawn_east', tol=15, site=KR)]),
 dict(id='E875b', recs='west-080', d0='0875-06', d1='0875-06-30', cult='Italian/Frankish', lvl='C', pos='morning and evening all June (high dec)', known='comet of 875 (no orbit)',
      obs=[V('875-06-15', sky='dawn', tol=15, site=ITA), V('875-06-15', sky='dusk', tol=15, site=ITA)]),
 dict(id='E877', recs='cn-tang-070', d0='0877-06', d1='', cult='Chinese', lvl='D', pos='none (lunar m5 = 877-06-15..07-14)',
      lit=('153P/Ikeya-Zhang', '877', 'Hasegawa & Nakano (proposed)'),
      obs=[V('877-06-30', tol=15)]),
 dict(id='E885', recs='cn-tang-071', d0='0885', d1='', cult='Chinese', lvl='B', pos='between 積水 and 積薪 (year only)',
      obs=[RD('885-07-01', 115, 26, 7, tol=182, step=4, label='885 積水-積薪')]),
 dict(id='E886', recs='cn-tang-072', d0='0886-06-13', d1='', cult='Chinese', lvl='A',
      pos='尾-箕 (06-13), through 北斗 and 攝提 (lunar m5)', min_ok=2,
      obs=[SPAN('886-06-13', '尾', '箕'), A('886-06-28', '北斗', tol=15, asterism_slop=6),
           A('886-07-05', '攝提', tol=15, asterism_slop=6)]),
 dict(id='E891', recs='cn-tang-073;west-081;west-082', d0='0891-05-10', d1='0891-07-05', cult='Chinese;Anglo-Saxon;Arabic', lvl='A',
      pos='三台 (05-12) -> E into 太微, tail to 大角/天市; 54 d; Baghdad 05-12', min_ok=2, known='comet of 891 (no orbit)',
      obs=[A('891-05-12', '三台', asterism_slop=5), A('891-05-28', '太微', tol=12, asterism_slop=5),
           V('891-05-12', site=BAG)]),
 dict(id='E892a', recs='cn-tang-074', d0='0892-06', d1='', cult='Chinese', lvl='D', pos='Chiyou banner, white hair-like broom star 2 chi',
      obs=[V('892-06-15', tol=15)]),
 dict(id='E892b', recs='cn-tang-075;cn-tang-076', d0='0892-12', d1='0892-12-31', cult='Chinese', lvl='B',
      pos='斗-牛 (lunar m11); SW tianchan (12-28)', min_ok=2,
      obs=[SPAN('892-12-10', '斗', '牛', tol=15), V('892-12-28', sky='dusk_west')]),
 dict(id='E893', recs='cn-tang-077', d0='0893-05-06', d1='0893-06-12', cult='Chinese', lvl='A',
      pos='上台 (05-06) -> E into 太微 -> 大角 -> 天市, 37 d', min_ok=3,
      obs=[RD('893-05-06', 137, 47, 6, label='05-06 上台'), A('893-05-22', '太微', tol=12, asterism_slop=5),
           A('893-06-02', '大角', tol=12, asterism_slop=6), A('893-06-12', '天市', tol=10)]),
 dict(id='E894a', recs='cn-tang-078', d0='0894-02', d1='', cult='Chinese', lvl='B', pos='鶉首 (井-鬼)',
      obs=[SPAN('894-02-15', '井', '鬼', tol=15)]),
 dict(id='E894b', recs='cn-tang-079', d0='0894-08', d1='', cult='Chinese', lvl='D', pos='yaoxing, neither hui nor bo',
      obs=[V('894-08-15', tol=15)]),
 dict(id='E896', recs='cn-tang-080', d0='0896-11', d1='', cult='Chinese', lvl='B', pos='虛-危, three moving guest stars',
      obs=[SPAN('896-11-20', '虛', '危', tol=15)]),
]


def ydec(s):
    s = s.strip(); neg = s.startswith('-'); s = s.lstrip('+-')
    p = s.split('-'); y = int(p[0])
    if len(p) > 1:
        dd = float(p[2]) if len(p) > 2 else 1
        y += (int(p[1]) - 1) / 12 + (dd - 1) / 365
    return -y if neg else y


def load_candidates():
    cands = []
    for r in csv.DictReader(open('/mnt/project-files/comets/orbits/predicted_returns.csv')):
        if not r['win_3sig_lo'] or 'before' in r['T_nbody']:
            continue
        lo, hi = jd(r['win_3sig_lo']), jd(r['win_3sig_hi'])
        if hi < jd('690-01-01') or lo > jd('910-12-31'):
            continue
        base = load_comet(r['name'])
        c = dict(base)
        q = float(r['nbody_q']); P = float(r['nbody_P_osc_y'])
        a = P ** (2 / 3)
        e = 1 - q / a if a > q else base['e']
        c.update(q=q, e=e, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
        cands.append(dict(comet=c, name=r['name'], n=int(r['n_back']), lo=lo, hi=hi, Tn=float(r['T_nbody_jd']),
                          naked=r['naked_eye'], src='predicted_returns N-body 3sig'))
    # periodic comets: cached N-body passages (match-700-899_nbody.py), window +-1 yr (+-150 d Halley)
    for key, name in [('1P', '1P/Halley'), ('109P', '109P/Swift-Tuttle'), ('55P', '55P/Tempel-Tuttle'), ('12P', '12P/Pons-Brooks')]:
        data = json.load(open(os.path.join(HERE, f'match-700-899_nbody_{key}.json')))
        ps = list(data.values())[0]
        base = load_comet(name)
        ps_sorted = sorted(ps, key=lambda p: -p['T'])
        for k, p in enumerate(ps_sorted):
            if not (jd('680-01-01') < p['T'] < jd('920-12-31')):
                continue
            c = dict(base); c.update(q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'])
            half = 150 if key == '1P' else 365
            cands.append(dict(comet=c, name=name, n=k + 1, lo=p['T'] - half, hi=p['T'] + half, Tn=p['T'],
                              naked='periodic', src=f'cached N-body passage, window +-{half} d'))
    return cands


def peak_and_duration(c, T, jd_center):
    days = np.arange(jd_center - 200, jd_center + 200, 2.0)
    mags = []; vis = 0
    for d in days:
        g = astro.comet_geometry(c['q'], c['e'], c['i'], c['om'], c['w'], np.array([T]), float(astro.ut_to_tt(d)))
        m = float(astro.comet_magnitude(c.get('M1') or 6.0, g['r'], g['delta'])[0])
        if g['elong'][0] >= 15:
            mags.append(m)
            if m <= 4.0:
                vis += 2
    return (min(mags) if mags else 99.0), vis


def fmt(j):
    return astro.fmt_jd(j, True)


def run_event(ev, cands, det):
    obs = ev['obs']
    n = len(obs)
    min_ok = ev.get('min_ok') or n
    j0 = jd(ev['d0'] if len(ev['d0']) > 7 else (ev['d0'] + '-15' if len(ev['d0']) == 7 else ev['d0'] + '-07-01'))
    j1 = jd(ev['d1']) if ev['d1'] and len(ev['d1']) >= 10 else j0
    rows = []
    for cd in cands:
        lo = max(cd['lo'], j0 - 365); hi = min(cd['hi'], j1 + 365)
        if lo >= hi:
            continue
        c = cd['comet']
        # coarse 2-d pass with relaxed min_ok (narrow solutions of close approaches fall between grid points)
        res = scan(c, obs, lo, hi, step=2.0, min_ok=max(1, min_ok - 2) if n >= 3 else max(1, min_ok - 1) if n == 2 else 1)
        if not res['n_solutions']:
            continue
        # refine at 0.25 d around coarse hits
        Tm = res['T'][res['mask']]
        grid = np.unique(np.concatenate([np.arange(t - 2, t + 2.01, 0.25) for t in Tm]))
        res2 = scan(c, obs, T_grid=grid, min_ok=min_ok)
        if not res2['n_solutions']:
            continue
        step_used = 0.25
        okT = res2['T'][res2['mask']]
        best = res2['solutions'][0]
        # best n_ok across all matching T
        per_ok = np.array([p['ok'] for p in res2['per_obs']]).sum(axis=0)
        nbest = int(per_ok[res2['mask']].max())
        matched_days = len(okT) * step_used
        win_days = cd['hi'] - cd['lo']
        wf = matched_days / win_days
        pk, vis = peak_and_duration(c, best['T_best'], j0)
        rows.append(dict(cd=cd, T_best=best['T_best'], T_lo=okT.min(), T_hi=okT.max(), n_ok=nbest, wf=wf,
                         matched_days=matched_days, peak=pk, vis=vis, failed=best['failed'],
                         nint=res2['n_solutions'], total_sep=best['total_sep']))
        det.write(f"\n## {ev['id']} x {cd['name']} n={cd['n']}  scan [{fmt(lo)}..{fmt(hi)}] matched {matched_days:.1f} d\n")
        for s in res2['solutions'][:3]:
            det.write(f"  T [{s['T_start_str']}..{s['T_end_str']}] best {s['T_best_str']} sep {s['total_sep']:.1f} n_ok {s['n_ok']} failed {s['failed']}\n")
            for o in s['obs']:
                det.write(f"     {o['label']}: RA {o['ra_date']:.1f} Dec {o['dec_date']:+.1f} m={o['mag']:.1f} el={o['elong']:.0f} D={o['delta']:.2f} {o['mansion'][0]}+{o['mansion'][1]:.1f}\n")
    return rows, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--events', default='')
    a = ap.parse_args()
    sel = set(a.events.split(',')) if a.events else None
    cands = load_candidates()
    print('candidate comet-returns:', len(cands), flush=True)
    det = open('/tmp/match-700-899_detail.txt', 'a')
    out_rows = []
    t0 = time.time()
    for ev in EVENTS:
        if sel and ev['id'] not in sel:
            continue
        t1 = time.time()
        rows, n = run_event(ev, cands, det)
        det.flush()
        lit = ev.get('lit')
        print(f"{ev['id']}: {len(rows)} fits ({time.time()-t1:.0f}s)", flush=True)
        for r in sorted(rows, key=lambda r: (-r['n_ok'], r['wf'])):
            cd = r['cd']
            cls = 'NEW-CANDIDATE'; ref = ''
            if lit and lit[0] == cd['name']:
                Tl = jd(lit[1] if len(lit[1]) > 4 else lit[1] + '-07-01')
                ref = f"{lit[2]}: T {lit[1]}"
                if (len(lit[1]) > 4 and r['T_lo'] - 10 <= Tl <= r['T_hi'] + 10) or (len(lit[1]) == 4 and r['T_lo'] - 400 <= Tl <= r['T_hi'] + 400):
                    cls = 'KNOWN-CONFIRMED'
                else:
                    cls = 'KNOWN-CONTRADICTED'
            strength = {'A': 'multi-position', 'B': 'single-position', 'C': 'direction-only (weak)', 'D': 'no position (very weak)'}[ev['lvl']]
            note = (f"constraint {ev['lvl']} {strength}; window={cd['src']} [{fmt(cd['lo'])[:11]}..{fmt(cd['hi'])[:11]}]; "
                    f"matched {r['matched_days']:.1f} d in {r['nint']} interval(s); naked_eye={cd['naked']}; M1={cd['comet'].get('M1')}; "
                    f"days m<=4 & elong>=15 within +-200 d: {r['vis']}")
            if r['failed']:
                note += f"; failed obs at T_best: {', '.join(r['failed'])}"
            if ev.get('known'):
                note += f"; record known_identification: {ev['known']}"
            out_rows.append(dict(event_id=ev['id'], record_ids=ev['recs'], date_first=ev['d0'], date_last=ev['d1'],
                                 cultures=ev['cult'], positions_used=ev['pos'], comet=cd['name'], return_n=cd['n'],
                                 T_best=fmt(r['T_best']), T_range_fit=f"{fmt(r['T_lo'])[:11]}..{fmt(r['T_hi'])[:11]}",
                                 n_obs_ok=r['n_ok'], n_obs_total=n, window_fraction=f"{r['wf']:.2e}",
                                 peak_mag=f"{r['peak']:.1f}", classification=cls, literature_ref=ref, notes=note))
        if lit and not any(r['cd']['name'] == lit[0] for r in rows):
            out_rows.append(dict(event_id=ev['id'], record_ids=ev['recs'], date_first=ev['d0'], date_last=ev['d1'],
                                 cultures=ev['cult'], positions_used=ev['pos'], comet=lit[0], return_n='', T_best='',
                                 T_range_fit='', n_obs_ok=0, n_obs_total=n, window_fraction='', peak_mag='',
                                 classification='KNOWN-CONTRADICTED', literature_ref=f"{lit[2]}: T {lit[1]}",
                                 notes='literature link not reproduced by scan over the predicted window'))
        if not rows:
            out_rows.append(dict(event_id=ev['id'], record_ids=ev['recs'], date_first=ev['d0'], date_last=ev['d1'],
                                 cultures=ev['cult'], positions_used=ev['pos'], comet='', return_n='', T_best='',
                                 T_range_fit='', n_obs_ok='', n_obs_total=n, window_fraction='', peak_mag='',
                                 classification='UNMATCHED', literature_ref='',
                                 notes=f"constraint {ev['lvl']}; no orbit in set fits" + (f"; record known_identification: {ev['known']}" if ev.get('known') else '')))
    fn = os.path.join(OUTDIR, f'{SLUG}.csv' if not sel else f'{SLUG}_partial.csv')
    cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
    with open(fn, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(out_rows)
    print('wrote', fn, len(out_rows), 'rows; total', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
