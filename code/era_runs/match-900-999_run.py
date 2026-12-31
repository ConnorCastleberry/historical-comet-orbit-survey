# match-900-999: match records dated 900-999 AD against orbits (MATCH_SPEC.md).
# Run from anywhere:  python3 match-900-999_run.py
import sys, os, csv, json, math, time, re
OC = '/mnt/project-files/comets/orbits/code'
sys.path.insert(0, OC); os.chdir(OC)
import numpy as np
import astro, mansions
from match import Observation as O, scan, load_comet, evaluate_obs

OUTDIR = '/mnt/project-files/comets/matches/'
SLUG = 'match-900-999'
CACHE = OUTDIR + 'code/' + SLUG + '_nbody_cache.json'
EPS = math.radians(23.44)


def ecl_ra(lam):
    """RA of date (deg) of ecliptic point at longitude lam (of date), beta=0."""
    l = math.radians(lam)
    return math.degrees(math.atan2(math.sin(l) * math.cos(EPS), math.cos(l))) % 360


def sign_range(l0, l1):
    return (ecl_ra(l0), ecl_ra(l1))


def mspan(m0, m1, date):
    """RA-of-date range from start of mansion m0 to end of mansion m1."""
    jd = astro.parse_date(date)
    return (float(mansions.mansion_ra_range(m0, jd)[0]), float(mansions.mansion_ra_range(m1, jd)[1]))


def J(ra, dec, rad):
    return dict(ra=ra, dec=dec, radius=rad, frame='j2000')

# ---------------------------------------------------------------------------
# Events. lit = (comet name, literature T) for literature-linked events.
# ---------------------------------------------------------------------------
EV = []


def ev(eid, recs, cultures, d0, d1, pos, obs, min_ok=None, lit=None, has_pos=True, note=''):
    EV.append(dict(id=eid, recs=recs, cultures=cultures, d0=d0, d1=d1, pos=pos, obs=obs,
                   min_ok=min_ok, lit=lit, has_pos=has_pos, note=note))

ev('E0900', 'cn-tang-081', 'Chinese', '0900-02-04', '0900-03-03', 'beside Huanzhe (Tianshi, ~alpha Her/beta Oph) month 1',
   [O('900-02-19', date_tol_days=15, date_step=3, label='900-02 Huanzhe', **J(257, 17, 6))])
ev('E0902', 'cn-tang-082', 'Chinese', '0902-02-11', '0903', 'below Huagai -> Yunu(polar) -> Gang; stayed into next year',
   [O('902-02-25', asterism='華蓋', asterism_slop=6, date_tol_days=14, date_step=3, label='902-02 Huagai'),
    O('902-03-04', dec_range=(55, 90), label='902-03-04 Gang (circumpolar)'),
    O('903-01-15', dec_range=(40, 90), date_tol_days=30, date_step=10, mag_limit=6, label='903 still visible')],
   min_ok=2)
ev('E0904', 'cn-tang-083', 'Chinese', '0904-06-30', '0904-06-30', 'east, 2nd watch, 20 zhang (wangshi: likely bolide)',
   [O('904-06-30', local_hour=21.5, label='904-06-30 any position')], has_pos=False,
   note='wangshi/crooked arrow: probably a bolide; no position')
ev('E0905', 'cn-tang-084;cn-tang-085;cn-tang-086;west-083;west-084;west-085', 'Chinese;Arabic', '0905-05-18', '0905-06-18',
   'NW dusk near Wuche (5/18); Beihe/Wenchang (5/22); sign Gemini (5/19-20); tail Xuanyuan->Tianshi (6/12). west-083 (end of Pisces) not used: impossible evening position',
   [O('905-05-18', asterism='五車', asterism_slop=8, sky='dusk_west', label='905-05-18 Wuche NW dusk'),
    O('905-05-20', ra_range=sign_range(60, 90), ra_slop=5, date_tol_days=1, label='905-05-20 sign Gemini (Arabic)', lat=33.3, lon=44.4),
    O('905-05-22', asterism='北河', asterism_slop=6, label='905-05-22 Beihe'),
    O('905-06-12', asterism='軒轅', asterism_slop=10, sky='dusk_west', label='905-06-12 Xuanyuan end of tail')],
   min_ok=3)
ev('E0905b', 'west-086', 'Anglo-Saxon', '0905-10-20', '0905-10-20', 'none (date only)',
   [O('905-10-20', lat=51.5, lon=-1.0, label='905-10-20 England any position')], has_pos=False)
ev('E0907', 'west-087', 'Arabic', '0906-10-22', '0907-10-10', 'western quarter (evening), year 294 AH',
   [O('907-04-16', sky='dusk_west', date_tol_days=176, date_step=8, lat=33.3, lon=44.4, label='294AH west')], has_pos=False)
ev('E0908', 'korea-japan-060', 'Korean', '0908-03', '0908-03', 'east (assumed dawn east), lunar 2nd month',
   [O('908-03-15', sky='dawn_east', date_tol_days=15, date_step=3, lat=35.8, lon=129.2, label='908-03 east')], has_pos=False)
ev('E0911', 'cn-tang-087', 'Chinese', '0911-05-31', '0911-06-28', 'guest star at Dizuo (alpha Her; alt. beta Leo tested separately)',
   [O('911-06-14', asterism='帝座', asterism_slop=4, date_tol_days=14, date_step=3, label='911-06 Dizuo (alpha Her)')])
ev('E0911b', 'cn-tang-087', 'Chinese', '0911-05-31', '0911-06-28', 'alt. reading Wudizuo (beta Leo)',
   [O('911-06-14', date_tol_days=14, date_step=3, label='911-06 Wudizuo (beta Leo)', **J(177.3, 14.6, 6))])
ev('E0912', 'cn-tang-088;cn-tang-089;insular-001;rus-slavic-001;rus-slavic-002;rus-slavic-003;rus-slavic-004;rus-slavic-005',
   'Chinese;Irish;Rus', '0912-05-13', '0912-05-15', 'Zhang (5/13); west of Lingtai (5/15); Rus/Irish: west, no position',
   [O('912-05-13', mansion='張', label='912-05-13 Zhang'),
    O('912-05-15', asterism='靈臺', asterism_slop=5, label='912-05-15 W of Lingtai')],
   lit=('1P/Halley', '912-07-18'))
ev('E0912alt', 'cn-tang-088;cn-tang-089', 'Chinese', '0912-07-12', '0912-07-14',
   'TEST: same ganzhi days shifted +60 d (renshen 912-07-12 Zhang; jiaxu 07-14 W of Lingtai), i.e. assuming a month error',
   [O('912-07-12', mansion='張', label='912-07-12 Zhang (+60d)'),
    O('912-07-14', asterism='靈臺', asterism_slop=5, label='912-07-14 W of Lingtai (+60d)')],
   min_ok=1, lit=('1P/Halley', '912-07-18'), note='date-shift hypothesis: record month (4th) may be in error')
ev('E0922', 'west-088', 'Arabic', '0922-09-26', '0922-10-25', 'east (dawn), sign Virgo, Jumada II 310',
   [O('922-10-10', ra_range=sign_range(150, 180), ra_slop=5, sky='dawn_east', date_tol_days=15, date_step=3,
      lat=33.3, lon=44.4, label='922-10 Virgo dawn east')])
ev('E0923', 'cn-tang-090', 'Chinese (Shu)', '0923-11-11', '0924-01-08', 'Yugui, 1+ zhang (month 10 or 11)',
   [O('923-12-10', mansion='鬼', date_tol_days=30, date_step=3, lat=30.7, lon=104.1, label='923-11/12 Yugui')])
ev('E0926', 'cn-tang-091', 'Chinese', '0926-04-15', '0926-05-14', 'guest star at "Tianku" (unidentified; tested as Kulou, Cen)',
   [O('926-04-20', asterism='庫樓', asterism_slop=8, date_tol_days=14, date_step=3, label='926-04 Tianku=Kulou?')])
ev('E0928', 'cn-tang-092', 'Chinese', '0928-12-13', '0928-12-15', 'SW evening, Niu 5 du, 3 nights',
   [O('928-12-13', mansion='牛', du=5, sky='dusk_west', label='928-12-13 Niu 5du SW dusk')])
ev('E0936', 'cn-tang-093;cn-tang-094', 'Chinese', '0936-09-21', '0936-12-08', 'Xu-Wei (9/21, 10/19 benji, 12/08 XWDS)',
   [O('936-09-21', ra_range=mspan('虛', '危', '936-09-21'), label='936-09-21 Xu-Wei'),
    O('936-10-19', ra_range=mspan('虛', '危', '936-10-19'), label='936-10-19 Xu-Wei'),
    O('936-12-08', ra_range=mspan('虛', '危', '936-12-08'), label='936-12-08 Xu-Wei')], min_ok=2)
ev('E0941', 'cn-tang-095;west-089', 'Chinese;Arabic', '0941-09-26', '0941-11-20', 'Fang 1 du west evening (10/18); Sco/Sag W evening Muharram 330',
   [O('941-10-18', mansion='房', du=1, sky='dusk_west', label='941-10-18 Fang 1du W dusk'),
    O('941-10-10', ra_range=sign_range(230, 250), ra_slop=5, sky='dusk_west', date_tol_days=15, date_step=3,
      lat=33.3, lon=44.4, label='941 Muharram Sco/Sag W')])
ev('E0943', 'cn-tang-096', 'Chinese', '0943-11-05', '0943-11-15', 'Jiao 9 du dawn east, tail W, ~10 d',
   [O('943-11-05', mansion='角', du=9, sky='dawn_east', label='943-11-05 Jiao 9du dawn E')])
ev('E0947', 'cn-tang-097;west-090', 'Chinese;Arabic', '0947-08-22', '0947-09-22', 'Zhang (9/12); east, Safar 336, 10 d',
   [O('947-09-12', mansion='張', label='947-09-12 Zhang'),
    O('947-09-06', sky='dawn_east', date_tol_days=15, date_step=3, lat=33.3, lon=44.4, label='947 Safar east')])
ev('E0956', 'cn-tang-098', 'Chinese', '0956-03-13', '0956-03-13', 'bo at Shen, tail SE',
   [O('956-03-13', mansion='參', label='956-03-13 Shen')])
ev('E0962', 'cn-song-001', 'Chinese', '0962-01-28', '0962-04-02', 'E of Zongren in Tianshi (1/28); entered Di (2/19); at Qixing, vanished (4/2)',
   [O('962-01-28', label='962-01-28 E of Zongren', **J(275, 8, 8)),
    O('962-02-19', mansion='氐', label='962-02-19 Di'),
    O('962-04-02', mansion='星', mag_limit=5, label='962-04-02 Qixing (vanished)')], min_ok=2)
ev('E0975', 'cn-song-002;cn-song-003;cn-song-004;west-091;west-092;west-093;west-094', 'Chinese;Anglo-Saxon;Arabic',
   '0975-08-02', '0975-10-24', 'Liu dawn E (8/3); through Gui ... to Dongbi after 83 d; Arabic: east 8/2-8/31',
   [O('975-08-03', mansion='柳', sky='dawn_east', label='975-08-03 Liu dawn E'),
    O('975-08-02', sky='dawn_east', lat=33.3, lon=44.4, label='975-08-02 Baghdad east'),
    O('975-10-24', mansion='壁', date_tol_days=6, date_step=2, mag_limit=5, label='975-10-24 Dongbi (end)')], min_ok=2)
ev('E0980', 'korea-japan-061', 'Korean', '0980-06', '0980-06', 'guest star at Dizuo (alpha Her)',
   [O('980-06-20', asterism='帝座', asterism_slop=4, date_tol_days=15, date_step=3, lat=38.0, lon=126.6, label='980-06 Dizuo')])
ev('E0983', 'cn-song-005', 'Chinese', '0983-04-03', '0983-04-03', 'E of Duanmen near (Nei)ping, moved north',
   [O('983-04-03', label='983-04-03 Duanmen/Neiping', **J(181, 4, 6))])
ev('E0989', 'cn-song-006;cn-song-007;cn-song-008;cn-song-009;cn-song-010;korea-japan-062;korea-japan-063',
   'Chinese;Japanese;Korean', '0989-08-12', '0989-10-18', 'NW of Beihe (8/12); W of Jishui in Dongjing dawn NE (8/13); dusk NW ~8/23; You Sheti; vanished at Kang ~9/11; Korea 10/18',
   [O('989-08-12', asterism='北河', asterism_slop=5, label='989-08-12 NW of Beihe'),
    O('989-08-13', mansion='井', sky='dawn_east', label='989-08-13 Dongjing dawn NE'),
    O('989-08-23', sky='dusk_west', date_tol_days=2, label='989-08-23 dusk NW'),
    O('989-08-30', date_tol_days=7, date_step=1, label='989 You Sheti ~8/23-9/6', **J(208, 18, 6)),
    O('989-09-11', mansion='亢', mag_limit=5, label='989-09-11 Kang (vanished)')],
   min_ok=4, lit=('1P/Halley', '989-09-05'))
ev('E0990', 'cn-song-011', 'Chinese', '0990-02-02', '0990-04-12', 'Zhen (2/2), retrograde 40 du to Zhang in 70 d',
   [O('990-02-02', mansion='軫', label='990-02-02 Zhen'),
    O('990-04-12', mansion='張', date_tol_days=5, date_step=2, mag_limit=5, label='990-04-12 Zhang (end)')])
ev('E0995', 'west-095', 'Anglo-Saxon', '0995', '0995', 'none (year only)',
   [O('995-07-02', date_tol_days=182, date_step=8, lat=51.5, lon=-1.0, label='995 England any')], has_pos=False)
ev('E0998', 'cn-song-012;cn-song-013;armenian-georgian-001', 'Chinese;Armenian', '0998-02-23', '0998-03-08', 'north of Yingshi, 14 d',
   [O('998-02-23', mansion='室', dec_range=(18, 70), label='998-02-23 N of Yingshi'),
    O('998-03-08', mag_limit=5, label='998-03-08 still visible (any pos)')])

# ---------------------------------------------------------------------------
# Candidates
# ---------------------------------------------------------------------------

def ydate(s):
    m = re.match(r'^\s*([+-]?\d+)(?:-(\d+))?(?:-(\d+))?', s)
    y = int(m.group(1)); mo = int(m.group(2) or 1); d = int(m.group(3) or 1)
    return astro.jd_from_calendar(y, mo, d)


def date_jd(s, end=False):
    s = s.strip()
    if re.fullmatch(r'\d{3,4}', s):
        return astro.jd_from_calendar(int(s), 12, 31) if end else astro.jd_from_calendar(int(s), 1, 1)
    if re.fullmatch(r'\d{3,4}-\d{2}', s):
        y, m = map(int, s.split('-'))
        return astro.jd_from_calendar(y, m, 28) if end else astro.jd_from_calendar(y, m, 1)
    return astro.parse_date(s)

PR = list(csv.DictReader(open('/mnt/project-files/comets/orbits/predicted_returns.csv', encoding='utf-8')))
EL = {r['name']: r for r in csv.DictReader(open('/mnt/project-files/comets/orbits/elements.csv', encoding='utf-8'))}
CACHEJ = json.load(open(CACHE))
PERIODIC = ['1P/Halley', '109P/Swift-Tuttle', '55P/Tempel-Tuttle', '12P/Pons-Brooks']


def candidates(lo, hi):
    out = []
    for r in PR:
        if not r['win_3sig_lo'] or not r['nbody_q'] or r['naked_eye'].startswith('n/a'):
            continue
        wlo, whi = ydate(r['win_3sig_lo']), ydate(r['win_3sig_hi'])
        if whi < lo or wlo > hi:
            continue
        c = load_comet(r['name'])
        c.update(q=float(r['nbody_q']), i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
        out.append(dict(comet=c, name=r['name'], n=int(r['n_back']), wlo=wlo, whi=whi,
                        Tn=float(r['T_nbody_jd']), M1src=r['M1_source']))
    for name in PERIODIC:
        c0 = load_comet(name)
        ps = CACHEJ[name]
        for k, p in enumerate(ps):
            nrev = k + 1
            h = 0.005 * nrev * c0['per_y'] * 365.25 + 60
            wlo, whi = p['T'] - h, p['T'] + h
            if whi < lo or wlo > hi:
                continue
            c = dict(c0); c.update(q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'])
            out.append(dict(comet=c, name=name, n=nrev, wlo=wlo, whi=whi, Tn=p['T'], M1src=EL[name]['M1_source']))
    return out


def fmt(jd):
    return astro.fmt_jd(jd, True)


def run_event(e, log):
    d0 = date_jd(e['d0']); d1 = date_jd(e['d1'], end=True)
    lo, hi = d0 - 365.25, d1 + 365.25
    nobs = len(e['obs']); mok = e['min_ok'] or nobs
    rows = []
    for cd in candidates(lo, hi):
        c = cd['comet']
        Tlo, Thi = max(lo, cd['wlo']), min(hi, cd['whi'])
        if Thi <= Tlo:
            continue
        res = scan(c, e['obs'], Tlo, Thi, step=2.0, min_ok=mok)
        geo = None
        if not res['solutions']:
            # geometry-only check (magnitude filter off) for the log
            import copy
            obs2 = [copy.copy(o) for o in e['obs']]
            for o in obs2:
                o.mag_limit = 99
            r2 = scan(c, obs2, Tlo, Thi, step=2.0, min_ok=mok)
            if r2['solutions']:
                s = r2['solutions'][0]
                geo = (cd['name'], cd['n'], s['T_best_str'], min(o['mag'] for o in s['obs']), r2['frac_T_ok'])
                if geo[3] < 8: log.append(f"  geometry-only (fails m<=limit): {cd['name']} n={cd['n']} T~{s['T_best_str']} peak m={geo[3]:.1f}")
            continue
        # refine each coarse interval at 0.25 d
        fine_sols = []; fine_len = 0.0
        for s in res['solutions']:
            r3 = scan(c, e['obs'], s['T_start'] - 4, s['T_end'] + 4, step=0.25, min_ok=mok)
            for s3 in r3['solutions']:
                fine_sols.append(s3)
                fine_len += (s3['T_end'] - s3['T_start']) + 0.25
        if not fine_sols:
            continue
        fine_sols.sort(key=lambda s: (-s['n_ok'], s['total_sep']))
        b = fine_sols[0]
        wfrac = fine_len / (cd['whi'] - cd['wlo'])
        peak = min(o['mag'] for o in b['obs'])
        # magnitude at last date
        last = O(e['d1'] if re.fullmatch(r'\d{4}-\d{2}-\d{2}', e['d1']) else fmt(d1)[:10])
        rl = evaluate_obs(c, last, np.array([b['T_best']]))
        Trng = f"{fmt(min(s['T_start'] for s in fine_sols))}..{fmt(max(s['T_end'] for s in fine_sols))} ({len(fine_sols)} intervals; total {fine_len:.1f} d)"
        cls = 'NEW-CANDIDATE'; ref = ''
        if e['lit']:
            if e['lit'][0] == cd['name']:
                cls = 'KNOWN-CONFIRMED'; ref = f"{e['lit'][0]} T={e['lit'][1]} (Yeomans & Kiang 1981; literature_known_ids.csv)"
        notes = []
        if not e['has_pos']:
            notes.append('WEAK: no usable position in record (date/sky only)')
        if b['failed']:
            notes.append('failed: ' + '; '.join(b['failed']))
        notes.append('obs: ' + ' | '.join(f"{o['label']}: RA{o['ra_date']:.0f} Dec{o['dec_date']:+.0f} {o['mansion'][0]} m{o['mag']:.1f} el{o['elong']:.0f}" for o in b['obs']))
        notes.append(f"m at d_last {float(rl['mag'][0]):.1f} (el {float(rl['elong'][0]):.0f})")
        notes.append(f"window {fmt(cd['wlo'])[:11]}..{fmt(cd['whi'])[:11]}, T_nbody {fmt(cd['Tn'])[:14]}, M1 {c['M1']} ({cd['M1src']})")
        if e['note']:
            notes.append(e['note'])
        rows.append(dict(event_id=e['id'], record_ids=e['recs'], date_first=e['d0'], date_last=e['d1'], cultures=e['cultures'],
                         positions_used=e['pos'], comet=cd['name'], return_n=cd['n'], T_best=b['T_best_str'],
                         T_range_fit=Trng, n_obs_ok=b['n_ok'], n_obs_total=nobs, window_fraction=f"{wfrac:.4f}",
                         peak_mag=f"{peak:.1f}", classification=cls, literature_ref=ref, notes='; '.join(notes)))
        log.append(f"  FIT {cd['name']} n={cd['n']} T_best {b['T_best_str']} {b['n_ok']}/{nobs} wfrac {wfrac:.4f} peak {peak:.1f}")
    if e['lit'] and not any(r['comet'] == e['lit'][0] for r in rows):
        rows.append(dict(event_id=e['id'], record_ids=e['recs'], date_first=e['d0'], date_last=e['d1'], cultures=e['cultures'],
                         positions_used=e['pos'], comet=e['lit'][0], return_n='', T_best='', T_range_fit='', n_obs_ok=0,
                         n_obs_total=nobs, window_fraction='', peak_mag='', classification='KNOWN-CONTRADICTED',
                         literature_ref=e['lit'][0] + ' ' + e['lit'][1], notes='literature comet does not fit positions'))
    if not rows:
        rows.append(dict(event_id=e['id'], record_ids=e['recs'], date_first=e['d0'], date_last=e['d1'], cultures=e['cultures'],
                         positions_used=e['pos'], comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0,
                         n_obs_total=nobs, window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref='',
                         notes=e['note']))
    return rows


if __name__ == '__main__':
    only = sys.argv[1:]
    allrows = []; log = []
    t0 = time.time()
    for e in EV:
        if only and e['id'] not in only:
            continue
        t1 = time.time()
        log.append(f"{e['id']} ({e['recs']}) min_ok={e['min_ok'] or len(e['obs'])}/{len(e['obs'])}")
        rows = run_event(e, log)
        log.append(f"  -> {len(rows)} rows, {time.time()-t1:.0f}s")
        print('\n'.join(log[-(len(rows) + 6):]), flush=True)
        allrows += rows
    cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
    tag = '_partial' if only else ''
    with open(OUTDIR + 'code/' + SLUG + '_raw' + tag + '.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(allrows)
    open(OUTDIR + 'code/' + SLUG + '_runlog' + tag + '.txt', 'w').write('\n'.join(log) + f"\nTOTAL {time.time()-t0:.0f}s\n")
    print('TOTAL', time.time() - t0)
