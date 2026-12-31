"""match-100-299: match records dated AD 100-299 against orbits (MATCH_SPEC.md).

Run from /mnt/project-files/comets/orbits/code/ :
    python3 /mnt/project-files/comets/matches/code/match-100-299_run.py [--only E13,E36]
Writes /mnt/project-files/comets/matches/match-100-299.csv and a detail log
(match-100-299_detail.txt) next to it.
"""
import sys, os, csv, json, math, re, time, argparse
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np
import astro, mansions, match
from match import Observation, scan

BASE = '/mnt/project-files/comets'
OUTCSV = f'{BASE}/matches/match-100-299.csv'
DETAIL = f'{BASE}/matches/code/match-100-299_detail.txt'
CACHE = f'{BASE}/matches/code/match-100-299_periodic_cache.json'

MAG_LIMIT = 5.0          # soft magnitude screen used in the scan (records: naked eye)
MAG_LIMIT_NOPOS = 3.0    # events with no position at all: demand a bright comet
STEP_COARSE = 2.0
STEP_FINE = 0.25

# ----------------------------------------------------------------- positions
def ra_union(names, date):
    """RA range of date spanning mansions names[0]..names[-1] (eastward)."""
    jd = astro.parse_date(date)
    lo, _ = mansions.mansion_ra_range(names[0], jd)
    l2, hi = mansions.mansion_ra_range(names[-1], jd)
    if hi < lo:
        hi += 360
    while hi - lo > 360:
        hi -= 360
    return (lo, hi)


def O(date, pos=None, tol=0.0, sky=None, label='', dec_range=None, slop=None, mag=MAG_LIMIT, step=None):
    """pos: 'M:井' | 'M:牛:6' (du) | 'MM:虛,危' (mansion span) | 'A:天市' | 'RD:ra,dec,rad' (J2000)"""
    kw = dict(date=date, sky=sky, date_tol_days=tol, mag_limit=mag, label=label or f'{date} {pos or sky or "-"}')
    if tol:
        kw['date_step'] = step or max(1.0, min(3.0, tol / 5))
    if pos:
        kind, _, val = pos.partition(':')
        if kind == 'M':
            p = val.split(':')
            kw['mansion'] = p[0]
            if len(p) > 1:
                kw['du'] = float(p[1])
        elif kind == 'MM':
            kw['ra_range'] = ra_union(val.split(','), date)
        elif kind == 'A':
            kw['asterism'] = val
            if slop is not None:
                kw['asterism_slop'] = slop
        elif kind == 'RD':
            ra, dec, rad = map(float, val.split(','))
            kw.update(ra=ra, dec=dec, radius=rad, frame='j2000')
    if dec_range:
        kw['dec_range'] = dec_range
    return Observation(**kw)


# tail: (date, compass direction the tail/rays point) ; lit: literature links
H = '1P/Halley'
EVENTS = [
 dict(id='E01', recs=['cn-early-088'], obs=[O('101-12-30', 'A:軒轅')], note='small guest star, no motion; nova candidate'),
 dict(id='E02', recs=['cn-early-089'], obs=[O('104-06-10', 'A:紫宮'), O('104-06-22', 'M:昴', tol=4)], dur=15),
 dict(id='E03', recs=['cn-early-090'], obs=[O('107-09-13', 'M:井')], note='guest star SW of Hu, no motion; nova candidate'),
 dict(id='E04', recs=['cn-early-091'], obs=[O('110-01-27', 'A:天苑', slop=6)], tail=('110-01-27', 'NE'), kreutz=True),
 dict(id='E05', recs=['cn-early-092'], obs=[O('110-07-15', 'RD:150,55,15')], tail=('110-07-15', 'SW'),
      note='position inferred: rays point SW to Shangtai (iota/kappa UMa), so head NE of it (RA~150 Dec~55 J2000, r=15)'),
 dict(id='E06', recs=['cn-early-093'], obs=[O('117-01-09', sky='dusk_west'), O('117-01-14', 'MM:虛,危'),
                                            O('117-02-08', 'MM:胃,昴', tol=20)]),
 dict(id='E07', recs=['cn-early-094', 'cn-early-095'],
      obs=[O('125-12-25', 'A:天市', tol=2), O('125-12-28', 'A:紫宮', tol=2), O('125-12-29', 'A:大陵', tol=2, slop=8)],
      dur=5, note='month of Li He memorial assumed = Yanguang 4 m11 (day13 = Dec 25); alternative early 126 not scanned'),
 dict(id='E08', recs=['cn-early-096'], obs=[O('126-03-23', 'A:太微')]),
 dict(id='E09', recs=['cn-early-097'], obs=[O('126-07-01', 'A:羽林', tol=180, step=10)], note='year-only date; stationary guest star'),
 dict(id='E10', recs=['cn-early-098'], obs=[O('127-10-28', 'MM:斗,危', dec_range=(-40, -5))],
      note='white vapour Beiluo->Dou; head unseen, region RA Dou..Wei, Dec -40..-5 used'),
 dict(id='E11', recs=['cn-early-099', 'cn-early-100'], obs=[O('132-01-29', 'M:牛:6'), O('132-02-28', 'MM:虛,危', tol=28, step=4)],
      tail=('132-01-29', 'SW')),
 dict(id='E12', recs=['cn-early-101', 'cn-early-102'], obs=[O('133-02-08', 'A:天苑', slop=6), O('133-02-12', 'A:玉井', tol=4, slop=6)],
      kreutz=True),
 dict(id='E13', recs=['cn-early-103'], obs=[O('141-03-27', 'MM:室,壁', sky='dawn_east'), O('141-04-16', 'M:奎:1'),
                                            O('141-04-22', 'MM:昴,畢', sky='dusk'), O('141-04-23', 'M:井'),
                                            O('141-05-05', 'A:軒轅', tol=10, slop=6)],
      tail=('141-03-27', 'SW'), lit=[(H, '141-03-22')]),
 dict(id='E14', recs=['cn-early-104', 'korea-japan-011'], obs=[O('149-10-19', 'A:天市'), O('149-10-22', 'A:天市')], dur=4,
      tail=('149-10-19', 'SE')),
 dict(id='E15', recs=['korea-japan-012'], obs=[O('153-11-15', sky='dawn_east', tol=15, mag=MAG_LIMIT_NOPOS)], nopos=True),
 dict(id='E16', recs=['korea-japan-013'], obs=[], note='guest star encroaching the Moon: no usable position; probably planet/star'),
 dict(id='E17', recs=['korea-japan-014'], obs=[O('158-03-20', 'A:北斗', tol=15)]),
 dict(id='E18', recs=['cn-early-105'], obs=[O('161-06-14', 'M:室'), O('161-07-14', 'M:心:1', tol=30, step=4)]),
 dict(id='E19', recs=['cn-early-106'], obs=[O('173-05-15', 'A:文昌', tol=15)], note='snake-like moving star; probably fireball'),
 dict(id='E20', recs=['cn-early-107'], obs=[O('178-09-14', 'M:亢', tol=15, dec_range=(-15, 30)), O('178-09-29', 'A:天市', tol=20),
                                            O('178-11-25', 'A:天苑', tol=20, slop=6)], dur=80),
 dict(id='E21', recs=['cn-early-108'], obs=[O('180-12-15', 'A:天狼', tol=45, step=5), O('181-01-20', 'M:張', tol=45, step=5)]),
 dict(id='E22', recs=['cn-early-109'], obs=[], note='Guanghe era (178-184) only; SE low; untestable'),
 dict(id='E23', recs=['cn-early-110', 'korea-japan-015'], obs=[O('182-08-31', 'A:三台', tol=15, slop=6), O('182-09-15', 'A:太微', tol=15)], dur=20),
 dict(id='E24', recs=['cn-early-111'], obs=[O('185-12-07', 'A:南門')], dur=600, note='SN 185 (supernova) - control case'),
 dict(id='E25', recs=['korea-japan-016'], obs=[O('186-11-15', sky='dusk_west', tol=15, mag=MAG_LIMIT_NOPOS)], dur=20, nopos=True),
 dict(id='E26', recs=['cn-early-112'], obs=[O('188-03-30', 'M:奎', tol=15), O('188-04-30', 'A:紫宮', tol=30, step=4)], dur=60),
 dict(id='E27', recs=['cn-early-113'], obs=[O('188-07-28', 'A:貫索'), O('188-08-04', 'A:天市', tol=7), O('188-08-12', 'M:尾', tol=14, step=2)],
      lit=[('109P/Swift-Tuttle', '188-07-10')]),
 dict(id='E28', recs=['cn-early-114', 'korea-japan-017'], obs=[O('191-10-20', 'MM:角,亢', tol=15, dec_range=(-45, -5))], kreutz=True),
 dict(id='E29', recs=['cn-early-115'], obs=[O('193-12-03', 'M:角'), O('193-12-25', 'A:天市', tol=20, step=4)], kreutz=True),
 dict(id='E30', recs=['cn-early-116'], obs=[O('200-11-06', 'MM:胃,畢')]),
 dict(id='E31', recs=['cn-early-117', 'cn-early-118', 'korea-japan-018'],
      obs=[O('204-11-25', 'M:井', tol=15), O('204-12-24', 'MM:鬼,星', tol=15), O('205-01-15', 'A:太微', tol=20, step=4)]),
 dict(id='E32', recs=['cn-early-119'], obs=[O('206-02-10', 'A:北斗', tol=15)], tail=('206-02-10', 'N'),
      note='tail through Zigong to the pole (pointing N)'),
 dict(id='E33', recs=['cn-early-120'], obs=[O('207-11-10', 'MM:翼,軫')]),
 dict(id='E34', recs=['cn-early-121'], obs=[O('213-01-24', 'A:五諸侯', tol=15)]),
 dict(id='E35', recs=['cn-early-122', 'korea-japan-019'], obs=[O('217-11-25', sky='dawn_east', tol=30, step=3, mag=MAG_LIMIT_NOPOS)],
      nopos=True, note='only "NE"; taken as dawn sky east (NE)', lit=[(H, '218-05-18')]),
 dict(id='E36', recs=['cn-early-123'], obs=[O('218-04-25', sky='dawn_east', tol=12), O('218-05-15', 'A:五車', sky='dusk', tol=12, slop=6),
                                            O('218-05-20', 'M:井', tol=12), O('218-06-01', 'A:軒轅', tol=15, slop=6),
                                            O('218-06-10', 'A:太微', tol=20, step=4)],
      lit=[(H, '218-05-18')]),
 dict(id='E37', recs=['cn-medieval-001'], obs=[O('222-11-04', 'A:太微')]),
 dict(id='E38', recs=['cn-medieval-002'], obs=[O('225-12-09', 'A:少微', slop=5), O('225-12-25', 'A:軒轅', tol=15, slop=5)]),
 dict(id='E39', recs=['cn-medieval-003'], obs=[O('232-12-03', 'M:翼')]),
 dict(id='E40', recs=['cn-medieval-004'], obs=[O('236-11-30', 'MM:房,尾'), O('236-12-01', sky='dawn_east'),
                                               O('236-12-15', 'A:天紀', tol=15, slop=6)], dur=15),
 dict(id='E41', recs=['cn-medieval-005'], obs=[O('238-08-15', 'M:張', tol=15)], dur=41,
      note='Jingchu calendar conversion; Sanguozhi alternative 237-08-26 scanned as E41b'),
 dict(id='E41b', recs=['cn-medieval-005'], obs=[O('237-08-26', 'M:張')], dur=41, note='alternative date (Sanguozhi 景初元年八月癸丑)'),
 dict(id='E42', recs=['cn-medieval-006'], obs=[O('238-09-30', 'M:危', dec_range=(20, 60)), O('238-10-11', 'A:天市', tol=1, slop=8)], dur=16,
      note='宗星 taken as the Zong stars in Tianshi (Oph/Her)'),
 dict(id='E43', recs=['cn-medieval-007'], obs=[O('240-11-10', 'M:尾', sky='dusk_west'), O('240-11-25', 'M:牛', tol=12),
                                               O('240-12-19', 'A:羽林', slop=6)], dur=39),
 dict(id='E44', recs=['cn-medieval-008'], obs=[O('245-09-18', 'M:星'), O('245-10-05', 'M:張', tol=12)], dur=23,
      lit=[('12P/Pons-Brooks', '245-09-15')]),
 dict(id='E45', recs=['cn-medieval-009'], obs=[O('246-12-17', 'M:軫', tol=31, step=3)], dur=156,
      note='ganzhi not in stated month: 246-11-17 or 247-01-16; tolerance covers both'),
 dict(id='E46', recs=['cn-medieval-010'], obs=[O('248-04-25', 'M:昴', tol=15)], tail=('248-04-25', 'SW')),
 dict(id='E47', recs=['cn-medieval-011'], obs=[O('248-08-21', 'M:翼', tol=15), O('248-09-15', 'M:軫', tol=20, step=4)], dur=42),
 dict(id='E48', recs=['cn-medieval-012'], obs=[O('251-12-31', 'M:室', tol=12)], dur=90, note='癸亥 12-21 vs Song shu 癸未 (252-01-10); tol covers both'),
 dict(id='E49', recs=['cn-medieval-013'], obs=[O('252-03-24', 'M:胃', sky='dusk_west')], dur=20, tail=('252-03-24', 'S'), kreutz=True),
 dict(id='E50', recs=['cn-medieval-014'], obs=[O('253-12-22', 'M:軫', tol=15)], dur=190, tail=('253-12-22', 'SE')),
 dict(id='E51', recs=['cn-medieval-015', 'cn-medieval-016'], obs=[O('254-12-12', 'MM:斗,牛', tol=15), O('255-02-09', 'MM:斗,女', tol=15)],
      kreutz=True, note='Wu-Chu field taken as Dou-Niu-Nu'),
 dict(id='E52', recs=['cn-medieval-017'], obs=[O('258-01-07', 'M:角', tol=15)]),
 dict(id='E53', recs=['cn-medieval-018'], obs=[O('259-11-23', 'A:太微'), O('259-11-29', 'M:軫', tol=2)], dur=7),
 dict(id='E54', recs=['korea-japan-020'], obs=[O('260-08-15', sky='dawn_east', tol=15, mag=MAG_LIMIT_NOPOS)], dur=25, nopos=True),
 dict(id='E55', recs=['cn-medieval-019'], obs=[O('262-12-02', 'M:亢')], dur=45),
 dict(id='E56', recs=['cn-medieval-020'], obs=[O('265-06-15', 'A:王良', tol=15)], dur=12, tail=('265-06-15', 'SE')),
 dict(id='E57', recs=['cn-medieval-021'], obs=[O('268-02-18', 'M:軫')]),
 dict(id='E58', recs=['cn-medieval-022', 'korea-japan-021'], obs=[O('269-10-27', 'A:紫宮', tol=15)]),
 dict(id='E59', recs=['cn-medieval-023'], obs=[O('275-01-28', 'M:軫', tol=15)]),
 dict(id='E60', recs=['cn-medieval-024', 'cn-medieval-025', 'cn-medieval-026'],
      obs=[O('276-08-11', 'A:大角', tol=15), O('276-08-22', 'M:氐'), O('276-09-10', 'A:太微', tol=15), O('276-10-09', 'M:翼', tol=15)]),
 dict(id='E61', recs=['cn-medieval-027'], obs=[O('277-03-06', sky='dusk_west', tol=15, mag=MAG_LIMIT_NOPOS)], nopos=True),
 dict(id='E62', recs=['cn-medieval-028'], obs=[O('277-05-05', 'M:胃', tol=15)]),
 dict(id='E63', recs=['cn-medieval-029'], obs=[O('277-06-03', 'A:紫宮', tol=15)], note='女御 (near pole) approximated by Zigong'),
 dict(id='E64', recs=['cn-medieval-030'], obs=[O('277-07-02', sky='dawn_east', tol=15, mag=MAG_LIMIT_NOPOS)], nopos=True),
 dict(id='E65', recs=['cn-medieval-031'], obs=[O('277-08-30', 'A:紫宮', tol=15)]),
 dict(id='E66', recs=['cn-medieval-032'], obs=[O('278-05-24', 'M:井', tol=15)], note='Chiyou banner; Song shu doubts a comet'),
 dict(id='E67', recs=['cn-medieval-033', 'cn-medieval-034'], obs=[O('279-04-13', 'M:柳', tol=15), O('279-05-12', 'A:紫宮', tol=15)],
      note='Liu: 279 m3 Liu and m4 Nüyu possibly same comet; 女御 approximated by Zigong'),
 dict(id='E68', recs=['cn-medieval-035'], obs=[O('279-08-09', 'A:紫宮', tol=15)]),
 dict(id='E69', recs=['cn-medieval-036'], obs=[O('281-09-15', 'M:張', tol=15)]),
 dict(id='E70', recs=['cn-medieval-037'], obs=[O('281-12-12', 'A:軒轅', tol=15)]),
 dict(id='E71', recs=['cn-medieval-038'], obs=[O('283-04-22', sky='dusk_west', mag=MAG_LIMIT_NOPOS)], nopos=True, kreutz=True),
 dict(id='E72', recs=['cn-medieval-039'], obs=[O('287-11-08', 'M:斗', tol=15)], dur=10),
 dict(id='E73', recs=['cn-medieval-040'], obs=[O('290-05-11', 'A:紫宮', tol=15)]),
 dict(id='E74', recs=['cn-medieval-041'], obs=[O('295-05-15', 'M:奎', tol=15), O('295-05-15', 'A:大陵', tol=15, slop=6),
                                               O('295-05-15', 'A:三台', tol=15, slop=6), O('295-05-15', 'A:軒轅', tol=15, slop=6),
                                               O('295-05-15', 'A:太微', tol=15)], note='lunar month 4 = May 1-30; every position allowed anywhere in the month; resume run: dusk requirement on Kui dropped (annals say "in the west" but a comet in Kui in May is W of the Sun = morning sky; with dusk it fails, without it Halley fits 4/5, Santai failing - Santai likely swept by the tail)', lit=[(H, '295-04-20')]),
 dict(id='E75', recs=['korea-japan-022'], obs=[], note='guest star encroaching the Moon: no usable position'),
 dict(id='E76', recs=['korea-japan-010'], obs=[O('128-09-20', tol=15, mag=MAG_LIMIT_NOPOS)], nopos=True, note='long star spanning the sky; no position'),
 dict(id='E77', recs=['west-043'], obs=[], note='stella crinita, undated within 138-161 (Antoninus Pius); literature: possibly Halley 141'),
 dict(id='E78', recs=['west-044'], obs=[], note='crinita stella, undated within 180-192 (Commodus)'),
]

KREUTZ = ('C/1843 D1', 'C/1882 R1', 'C/1963 R1', 'C/1965 S1', 'C/1970 K1')

# ----------------------------------------------------------------- helpers
def ydate(s):
    m = re.match(r'^([+-]?\d+)-(\d+)-(\d+)', s.strip())
    return astro.jd_from_calendar(int(m.group(1)), int(m.group(2)), int(m.group(3)))


def load_returns():
    els = {r['name']: r for r in match.load_elements()}
    hist_els = {r['name']: r for r in csv.DictReader(open(f'{BASE}/orbits/elements_historic.csv', encoding='utf-8'))}
    def el_for(name):
        if name in els: return els[name]
        for k, v in hist_els.items():
            if name == k or name.startswith(k + ' ') or k.startswith(name.split(' (')[0]):
                return v
        return None
    out = []
    rows = [(r, '') for r in csv.DictReader(open(f'{BASE}/orbits/predicted_returns.csv', encoding='utf-8'))]
    rows += [(r, 'historic') for r in csv.DictReader(open(f'{BASE}/orbits/predicted_returns_historic.csv', encoding='utf-8'))]
    for r, src in rows:
        if r['name'][:3] in ('1P/', '109', '55P', '12P'):
            continue
        if not r['nbody_om']:
            e0 = el_for(r['name'])
            if e0 is None:
                continue
            r = dict(r, nbody_om=e0['om'], nbody_w=e0['w'], nbody_q=r['nbody_q'] or e0['q'], nbody_i=r['nbody_i'] or e0['i'])
        try:
            lo, hi = ydate(r['win_3sig_lo']), ydate(r['win_3sig_hi'])
        except Exception:
            continue
        out.append(dict(name=r['name'], n=int(r['n_back']), lo=lo, hi=hi, T_nb=float(r['T_nbody_jd']) if r['T_nbody_jd'] else None,
                        q=float(r['nbody_q'] or r['q']), i=float(r['nbody_i'] or r['i']), om=float(r['nbody_om'] or 0),
                        w=float(r['nbody_w'] or 0), e=float(r['e']), M1=float(r['M1'] or 6), M1src=r['M1_source'],
                        has_nb=bool(r['T_nbody_jd']), src=src))
    # periodic comets from N-body cache (osculating elements at each passage)
    cache = json.load(open(CACHE))
    M1 = {'1P/Halley': 5.5, '109P/Swift-Tuttle': 4.0, '55P/Tempel-Tuttle': 9.0, '12P/Pons-Brooks': 5.0}
    P = {'1P/Halley': 75.9, '109P/Swift-Tuttle': 133.3, '55P/Tempel-Tuttle': 33.24, '12P/Pons-Brooks': 71.2}
    nback0 = {'1P/Halley': 1986, '109P/Swift-Tuttle': 1992, '55P/Tempel-Tuttle': 1998, '12P/Pons-Brooks': 2024}
    # Halley's returns in this era are established from the records themselves (Yeomans & Kiang 1981):
    # restrict its window to +-120 d around those T so a Halley 'fit' cannot land years off (resume run fix).
    HALLEY_LIT = [astro.jd_from_calendar(66, 1, 26), astro.jd_from_calendar(141, 3, 22), astro.jd_from_calendar(218, 5, 17),
                  astro.jd_from_calendar(295, 4, 20)]
    for name, ps in cache.items():
        for p in ps:
            n = round((nback0[name] - (p['T'] - 1721057.5) / 365.25) / P[name])
            half = (0.005 * n * P[name]) * 365.25 + 30
            if name == '1P/Halley':
                tl = min(HALLEY_LIT, key=lambda t: abs(t - p['T']))
                if abs(tl - p['T']) < 400:
                    out.append(dict(name=name, n=n, lo=tl - 120, hi=tl + 120, T_nb=p['T'], q=p['q'], i=p['i'], om=p['om'], w=p['w'],
                                    e=p['e'], M1=M1[name], M1src='literature_approx', has_nb=True, periodic=True))
                    continue
            out.append(dict(name=name, n=n, lo=p['T'] - half, hi=p['T'] + half, T_nb=p['T'], q=p['q'], i=p['i'], om=p['om'], w=p['w'],
                            e=p['e'], M1=M1[name], M1src='literature_approx', has_nb=True, periodic=True))
    return out


def comet_dict(c):
    tp = c['T_nb'] or c['lo']
    return dict(name=c['name'], q=c['q'], e=c['e'], i=c['i'], om=c['om'], w=c['w'], tp=tp, M1=c['M1'], n=4.0)


COMPASS = dict(N=0, NE=45, E=90, SE=135, S=180, SW=225, W=270, NW=315)


def antisolar_pa(ra, dec, sra, sdec):
    """position angle (deg E of N) of the direction pointing away from the Sun, at the comet."""
    ra, dec, sra, sdec = map(np.radians, (ra, dec, sra, sdec))
    pa_sun = math.atan2(math.sin(sra - ra), math.cos(dec) * math.tan(sdec) - math.sin(dec) * math.cos(sra - ra))
    return (math.degrees(pa_sun) + 180) % 360


def geom_at(c, date_jd_ut, T):
    jd_tt = float(astro.ut_to_tt(date_jd_ut))
    g = astro.comet_geometry(c['q'], c['e'], c['i'], c['om'], c['w'], np.array([T]), jd_tt)
    return {k: float(np.atleast_1d(v)[0]) for k, v in g.items()}


def evaluate(ev, c, log):
    obs = ev['obs']
    n = len(obs)
    jds = [o.jd_ut() for o in obs]
    d0 = min(j - o.date_tol_days for j, o in zip(jds, obs)); d1 = max(j + o.date_tol_days for j, o in zip(jds, obs))
    lo = max(c['lo'], d0 - 365.25); hi = min(c['hi'], d1 + 365.25)
    if hi <= lo:
        return None
    cm = comet_dict(c)
    min_ok = n if n <= 2 else n - 1
    res = scan(cm, obs, lo, hi, step=STEP_COARSE, min_ok=min_ok)
    if not res['solutions']:
        return dict(fit=False, scanned=(lo, hi))
    # refine each coarse interval at 0.25 d
    good = []
    for s in res['solutions']:
        r2 = scan(cm, obs, s['T_start'] - STEP_COARSE, s['T_end'] + STEP_COARSE, step=STEP_FINE, min_ok=min_ok)
        good.extend(r2['solutions'])
    anchor = obs[ev.get('anchor', 0)].label or str(obs[ev.get('anchor', 0)].date)
    good = [s for s in good if anchor not in s['failed']]   # the first (dated) sighting must always fit
    if not good:
        return dict(fit=False, scanned=(lo, hi))
    best_n = max(s['n_ok'] for s in good)
    fine_days = sum(s['T_end'] - s['T_start'] + STEP_FINE for s in good if s['n_ok'] >= min_ok)
    good.sort(key=lambda s: (-s['n_ok'], s['total_sep']))
    b = good[0]
    full = c['hi'] - c['lo']
    peak = min(o['mag'] for o in b['obs'])
    # tail check
    tail_txt = ''
    if ev.get('tail'):
        td, tdir = ev['tail']
        g = geom_at(cm, astro.parse_date(td) + (21 - 108.9 / 15) / 24, b['T_best'])
        pa = antisolar_pa(g['ra_date'], g['dec_date'], g['sun_ra_date'], g['sun_dec_date'])
        diff = abs((pa - COMPASS[tdir] + 180) % 360 - 180)
        tail_txt = f'tail: antisolar PA {pa:.0f} vs recorded {tdir} ({COMPASS[tdir]}): diff {diff:.0f} deg -> {"OK" if diff <= 67.5 else "INCONSISTENT"}'
    dur_txt = ''
    if ev.get('dur') and n:
        dend = jds[0] + ev['dur']
        g = geom_at(cm, dend, b['T_best'])
        mend = astro.comet_magnitude(cm['M1'], g['r'], g['delta'], 4.0)
        dur_txt = f'duration {ev["dur"]} d: predicted m at end {float(mend):.1f}, elong {g["elong"]:.0f}'
    rng = f"{astro.fmt_jd(min(s['T_start'] for s in good))}..{astro.fmt_jd(max(s['T_end'] for s in good))}"
    log.write(f"\n--- {ev['id']} x {c['name']} (n_back {c['n']}) scanned {astro.fmt_jd(lo)}..{astro.fmt_jd(hi)}; "
              f"fit days {fine_days:.2f}; best n_ok {best_n}/{n}\n")
    log.write(match.describe(dict(T=np.array([lo, hi]), frac_T_ok=fine_days / (hi - lo), n_solutions=len(good), solutions=good[:3],
                                  best_any_T=b['T_best'], best_any_sep=b['total_sep'])) + '\n')
    if tail_txt: log.write('  ' + tail_txt + '\n')
    if dur_txt: log.write('  ' + dur_txt + '\n')
    return dict(fit=True, T_best=b['T_best'], T_range=rng, n_ok=b['n_ok'], n=n, frac=fine_days / full,
                frac_scan=fine_days / (hi - lo), fit_days=fine_days, win_years=full / 365.25, peak=peak, tail=tail_txt,
                dur=dur_txt, failed=b['failed'], sep=b['total_sep'], scanned=(lo, hi))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--only'); a = ap.parse_args()
    t0 = time.time()
    comets = load_returns()
    recs = {}
    import glob
    for f in sorted(glob.glob(f'{BASE}/records/*.csv')) + sorted(glob.glob(f'{BASE}/records2/*.csv')):
        if 'literature' in f: continue
        for r in csv.DictReader(open(f, encoding='utf-8')):
            recs[r['id']] = r
    events = [e for e in EVENTS if not a.only or e['id'] in a.only.split(',')]
    rows = []
    log = open(DETAIL, 'w', encoding='utf-8')
    for ev in events:
        rr = [recs[i] for i in ev['recs']]
        dates = sorted(r['date_julian'] for r in rr)
        cultures = ';'.join(sorted({r['culture'] for r in rr}))
        positions = ' | '.join(o.label for o in ev['obs'])
        base = dict(event_id=ev['id'], record_ids=';'.join(ev['recs']), date_first=dates[0], date_last=dates[-1], cultures=cultures,
                    positions_used=positions)
        lit = ev.get('lit', [])
        fits = []
        if ev['obs']:
            ejd = ev['obs'][0].jd_ut()
            for c in comets:
                if c['hi'] < ejd - 400 - 200 or c['lo'] > ejd + 400 + 200:
                    continue
                r = evaluate(ev, c, log)
                if r and r['fit']:
                    fits.append((c, r))
        log.flush()
        print(ev['id'], len(fits), 'fits', f'{time.time()-t0:.0f}s', flush=True)
        for c, r in fits:
            litref = ''
            cls = 'NEW-CANDIDATE'
            for (ln, lT) in lit:
                if ln == c['name']:
                    cls = 'KNOWN-CONFIRMED'
                    litref = f'{ln} T={lT}'
            notes = []
            if ev.get('kreutz') and c['name'].startswith(KREUTZ):
                litref = litref or 'Kreutz-group suspect (Hasegawa 1979/1980; England 2002) - no specific orbit'
            # strength
            if c.get('periodic'):
                strength = 'periodic comet, N-body T known'
            elif r['win_years'] <= 30:
                strength = 'moderate (3sig window <= 30 yr)'
            else:
                strength = f'weak (3sig window {r["win_years"]:.0f} yr: return date unconstrained, fit is geometric only)'
            if ev.get('nopos'):
                strength = 'very weak (no position in record) / ' + strength
            if r['peak'] > 4.0:
                strength += f'; faint (peak m {r["peak"]:.1f} with M1={c["M1"]} {c["M1src"]})'
            if c['name'] == '12P/Pons-Brooks' and ev['id'] != 'E44' and abs(r['T_best'] - astro.jd_from_calendar(245, 10, 1)) < 30 * 365.25:
                strength += '; CONFLICTS with the 12P return T~245 (E44, literature link) - only one 12P perihelion per ~71 yr, so at most one of these can be right'
            if c.get('src') == 'historic':
                strength += '; orbit from orbits/elements_historic.csv + predicted_returns_historic.csv'
            notes.append(strength)
            notes.append(f'fit days {r["fit_days"]:.1f} of scanned {(r["scanned"][1]-r["scanned"][0]):.0f} d (scan frac {r["frac_scan"]:.4f})')
            if c.get('T_nb'):
                notes.append(f'N-body T {astro.fmt_jd(c["T_nb"])}; best-T offset {(r["T_best"]-c["T_nb"]):+.0f} d')
            if r['failed']:
                notes.append('failed obs: ' + ', '.join(r['failed']))
            if r['tail']: notes.append(r['tail'])
            if r['dur']: notes.append(r['dur'])
            if ev.get('note'): notes.append(ev['note'])
            rows.append(dict(base, comet=c['name'], return_n=c['n'], T_best=astro.fmt_jd(r['T_best'], True), T_range_fit=r['T_range'],
                             n_obs_ok=r['n_ok'], n_obs_total=r['n'], window_fraction=f"{r['frac']:.2e}", peak_mag=f"{r['peak']:.1f}",
                             classification=cls, literature_ref=litref, notes='; '.join(notes)))
        fitnames = {c['name'] for c, _ in fits}
        for (ln, lT) in lit:
            if ln not in fitnames:
                rows.append(dict(base, comet=ln, return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=len(ev['obs']),
                                 window_fraction='', peak_mag='', classification='KNOWN-CONTRADICTED', literature_ref=f'{ln} T={lT}',
                                 notes=ev.get('note', '')))
        if not fits:
            nt = 'no orbit in set fits' if ev['obs'] else 'not testable (no usable position/date)'
            rows.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=len(ev['obs']),
                             window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref='',
                             notes=nt + ('; ' + ev['note'] if ev.get('note') else '')))
    cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
    out = OUTCSV if not a.only else OUTCSV.replace('.csv', '_partial.csv')
    with open(out, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    print('done', len(rows), 'rows', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
