"""Match pre -100 (before 101 BC) comet records against orbits (MATCH_SPEC.md).

Run:  python3 match-pre-100bc_run.py            (all events)
      python3 match-pre-100bc_run.py E22 E27    (subset, prints only)
Writes /mnt/project-files/comets/matches/match-pre-100bc.csv
"""
import sys, os, csv, json, math, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
os.chdir('/mnt/project-files/comets/orbits/code')
import numpy as np
import astro, mansions
from match import Observation, scan, load_comet, evaluate_obs

ORB = '/mnt/project-files/comets/orbits/'
OUTDIR = '/mnt/project-files/comets/matches/'
PASS = OUTDIR + 'code/match-pre-100bc_periodic_passages.json'
J = astro.parse_date
DAY = 1.0

# ---------------------------------------------------------------- events
# obs spec: dict(date, tol, **Observation kwargs).  'variants': list of obs lists.
def ra_span(m1, m2, date):
    """RA range (deg, of date) from start of mansion m1 to end of mansion m2."""
    jd = J(date)
    lo, _ = mansions.mansion_ra_range(m1, jd)
    _, hi = mansions.mansion_ra_range(m2, jd)
    if hi < lo: hi += 360
    return (lo, hi)

EVENTS = [
 dict(id='E01', recs='cn-early-001', d0='-1045', d1='-1045', cult='Chinese', pos='none (year of Zhou conquest)',
      obs=[dict(date='-1045-06-30', tol=230)], lit=('1P/Halley', '-1057-12-01', 'Chang 1979; Pankenier et al. 2008 (disputed; record often dated -1057)')),
 dict(id='E02', recs='cn-early-002', d0='-962', d1='-962', cult='Chinese', pos='紫微 (spring)',
      obs=[dict(date='-962-04-01', tol=60, asterism='紫宮')]),
 dict(id='E03', recs='cn-early-003;cn-early-004;cn-early-005', d0='-612-06', d1='-612-08', cult='Chinese', pos='入北斗 (entered the Dipper)',
      obs=[dict(date='-612-07-06', tol=40, asterism='北斗')], lit=('1P/Halley', '-613', 'Kiang 1972; Yeomans & Kiang 1981 (disputed)')),
 dict(id='E04', recs='cn-early-006', d0='-532-12', d1='-532-12', cult='Chinese', pos='婺女',
      obs=[dict(date='-532-12-15', tol=25, mansion='女')]),
 dict(id='E05', recs='cn-early-007;cn-early-008', d0='-524-08', d1='-524-11', cult='Chinese', pos='大辰 (房-心-尾), reaching west to the Milky Way',
      obs=[dict(date='-524-09-30', tol=60, ra_range=ra_span('房', '尾', '-524-09-30'))]),
 dict(id='E06', recs='cn-early-009;cn-early-010', d0='-515', d1='-515', cult='Chinese', pos='出東北 (northeast -> dawn)',
      obs=[dict(date='-515-06-30', tol=200, sky='dawn_east')]),
 dict(id='E07', recs='cn-early-011', d0='-499', d1='-499', cult='Chinese', pos='none', obs=[dict(date='-499-06-30', tol=200)]),
 dict(id='E08', recs='cn-early-012', d0='-481-09', d1='-481-12', cult='Chinese', pos='于東方, seen at dawn (Gongyang)',
      obs=[dict(date='-481-10-30', tol=60, sky='dawn_east')]),
 dict(id='E09', recs='cn-early-013', d0='-480', d1='-480', cult='Chinese', pos='none', obs=[dict(date='-480-06-30', tol=200)]),
 dict(id='E10', recs='west-001', d0='-479', d1='-479', cult='Greek (Pliny)', pos='none (horn-shaped, Salamis)', obs=[dict(date='-479-07-01', tol=120)]),
 dict(id='E11', recs='cn-early-014', d0='-469', d1='-469', cult='Chinese', pos='none', obs=[dict(date='-469-06-30', tol=200)]),
 dict(id='E12', recs='cn-early-015;west-002', d0='-467', d1='-465', cult='Chinese;Greek', pos='evening (west) [Aristotle]',
      obs=[dict(date='-466-10-01', tol=450, sky='dusk_west')], lit=('1P/Halley', '-465-07-18', 'Yeomans & Kiang 1981; Graham & Hintz 2010 (proposed)')),
 dict(id='E13', recs='cn-early-016', d0='-441', d1='-441', cult='Chinese', pos='none', obs=[dict(date='-441-06-30', tol=200)]),
 dict(id='E14', recs='west-003', d0='-426-12', d1='-425-01', cult='Greek (Aristotle)', pos='toward the north, near winter solstice',
      obs=[dict(date='-426-12-28', tol=25, dec_range=(25, 90))]),
 dict(id='E15', recs='west-004;west-005;west-006', d0='-372-12', d1='-371-02', cult='Greek (Aristotle, Callisthenes, Diodorus)',
      pos='evening, equinoctial west -> belt of Orion (參)',
      obs=[dict(date='-372-12-25', tol=40, sky='dusk_west', min_elong=8, label='dusk W'),
           dict(date='-371-02-01', tol=30, asterism='參', label='Orion belt')],
      lit=('Kreutz progenitor', '-371-01-20', 'Sekanina & Chodas 2007; Sekanina & Kracht 2022 (proposed X/-371)')),
 dict(id='E16', recs='cn-early-017', d0='-360', d1='-360', cult='Chinese', pos='見西方 (west)', obs=[dict(date='-360-06-30', tol=200, sky='dusk_west')]),
 dict(id='E17', recs='west-007', d0='-345', d1='-345', cult='Roman (Pliny)', pos='none', obs=[dict(date='-345-06-30', tol=250)]),
 dict(id='E18', recs='west-008', d0='-343', d1='-343', cult='Greek (Diodorus/Plutarch)', pos='none (torch, Timoleon)', obs=[dict(date='-343-06-30', tol=200)]),
 dict(id='E19', recs='west-009', d0='-340-07', d1='-339-06', cult='Greek (Aristotle)', pos='near the celestial equator, not evening',
      obs=[dict(date='-339-01-01', tol=180, dec_range=(-12, 12))]),
 dict(id='E20', recs='cn-early-018', d0='-304', d1='-304', cult='Chinese', pos='none', obs=[dict(date='-304-06-30', tol=200)]),
 dict(id='E21', recs='cn-early-019', d0='-302', d1='-302', cult='Chinese', pos='none', obs=[dict(date='-302-06-30', tol=200)]),
 dict(id='E22', recs='cn-early-020', d0='-295', d1='-295', cult='Chinese', pos='none', obs=[dict(date='-295-06-30', tol=200)]),
 dict(id='E23', recs='cn-early-021', d0='-239-04', d1='-239-07', cult='Chinese', pos='east (dawn) -> north -> west (dusk, 5th month)',
      obs=[dict(date='-239-04-25', tol=25, sky='dawn_east', label='E dawn'),
           dict(date='-239-05-20', tol=20, dec_range=(25, 90), label='north'),
           dict(date='-239-06-10', tol=20, sky='dusk_west', label='W dusk')],
      lit=('1P/Halley', '-239-05-25', 'Yeomans & Kiang 1981 (established)')),
 dict(id='E24', recs='cn-early-022;cn-early-023', d0='-237-05', d1='-237-09', cult='Chinese', pos='west, then north; from 斗 southward; 80 d',
      obs=[dict(date='-237-06-15', tol=45, sky='dusk_west', label='W'),
           dict(date='-237-07-20', tol=45, dec_range=(25, 90), label='north')]),
 dict(id='E25', recs='cn-early-024', d0='-233-02', d1='-233-02', cult='Chinese', pos='見東方 (east)', obs=[dict(date='-233-02-15', tol=20, sky='dawn_east')]),
 dict(id='E26', recs='cn-early-025', d0='-203-08-14', d1='-203-09-12', cult='Chinese', pos='孛于大角 (Arcturus), ~10-20 d',
      obs=[dict(date='-203-08-28', tol=15, asterism='大角')]),
 dict(id='E27', recs='cn-early-026', d0='-171-04', d1='-171-07', cult='Chinese', pos='出于東方 (east), summer', obs=[dict(date='-171-05-31', tol=50, sky='dawn_east')]),
 dict(id='E28', recs='west-010', d0='-163-09', d1='-163-11', cult='Babylonian', pos='east, path of Anu near Pleiades (昴) -> path of Ea (south)',
      obs=[dict(date='-163-10-05', tol=15, asterism='昴', label='Pleiades'),
           dict(date='-163-11-05', tol=15, dec_range=(-70, -10), label='path of Ea')],
      lit=('1P/Halley', '-163-11-12', 'Stephenson, Yau & Hunger 1985 (established)')),
 dict(id='E29', recs='cn-early-027', d0='-161-02-06', d1='-161-02-06', cult='Chinese', pos='夕出西南 (evening SW)', obs=[dict(date='-161-02-06', tol=0, sky='dusk_west')]),
 dict(id='E30', recs='cn-early-028', d0='-156-10-03', d1='-156-10-31', cult='Chinese', pos='west; head at 尾-箕, tail to 虛-危; 16 d',
      obs=[dict(date='-156-10-17', tol=14, sky='dusk_west', ra_range=ra_span('尾', '箕', '-156-10-17'))]),
 dict(id='E31', recs='cn-early-029', d0='-154-01', d1='-154-01', cult='Chinese', pos='southwest (evening)', obs=[dict(date='-154-01-15', tol=20, sky='dusk_west')]),
 dict(id='E32', recs='cn-early-030', d0='-154-09', d1='-154-09', cult='Chinese', pos='出東北 (NE, dawn)', obs=[dict(date='-154-09-15', tol=20, sky='dawn_east')]),
 dict(id='E33', recs='cn-early-031', d0='-153-02', d1='-153-02', cult='Chinese', pos='出西方 (west)', obs=[dict(date='-153-02-15', tol=20, sky='dusk_west')]),
 dict(id='E34', recs='cn-early-032', d0='-147-05', d1='-147-05', cult='Chinese', pos='northwest (evening)', obs=[dict(date='-147-05-15', tol=20, sky='dusk_west')]),
 dict(id='E35', recs='west-011', d0='-147', d1='-147', cult='Roman (Seneca)', pos='none', obs=[dict(date='-147-06-30', tol=250)]),
 dict(id='E36', recs='cn-early-033;cn-early-034', d0='-146-05-13', d1='-146-05-28', cult='Chinese', pos='NW evening, in 觜觿; 15 d',
      obs=[dict(date='-146-05-13', tol=0.5, sky='dusk_west', asterism='觜觿')]),
 dict(id='E37', recs='west-012', d0='-146', d1='-146', cult='Roman (Obsequens)', pos='none; 32 d', obs=[dict(date='-146-06-30', tol=200)]),
 dict(id='E38', recs='cn-early-035', d0='-146-08-06', d1='-146-08-16', cult='Chinese', pos='房南 -> 心東北 -> 尾北 -> 箕北 (daily)',
      obs=[dict(date='-146-08-06', tol=0.5, mansion='房', sky='dusk_west', label='08-06 房S SW'),
           dict(date='-146-08-07', tol=0.5, mansion='心', label='08-07 心NE'),
           dict(date='-146-08-08', tol=0.5, mansion='尾', label='08-08 尾N'),
           dict(date='-146-08-11', tol=0.5, mansion='箕', label='08-11 箕N')], min_ok=3),
 dict(id='E39', recs='cn-early-036', d0='-146-10', d1='-146-10', cult='Chinese', pos='northwest (evening)', obs=[dict(date='-146-10-15', tol=20, sky='dusk_west')]),
 dict(id='E40', recs='cn-early-037;cn-early-038', d0='-137-04-09', d1='-137-06-06', cult='Chinese', pos='注(柳)-張 -> 太微 -> 紫宮 -> 天紀 -> 織女',
      obs=[dict(date='-137-04-23', tol=15, ra_range=ra_span('柳', '張', '-137-04-23'), label='柳張'),
           dict(date='-137-04-30', tol=20, asterism='太微', label='太微'),
           dict(date='-137-05-06', tol=20, asterism='紫宮', label='紫宮'),
           dict(date='-137-05-20', tol=15, asterism='天紀', label='天紀'),
           dict(date='-137-05-28', tol=12, asterism='織女', label='織女')], min_ok=4),
 dict(id='E41', recs='cn-early-039', d0='-137-08', d1='-137-08', cult='Chinese', pos='northwest (evening)', obs=[dict(date='-137-08-15', tol=20, sky='dusk_west')]),
 dict(id='E42', recs='west-013;west-014', d0='-137-04', d1='-136-03', cult='Greek (Seneca);Babylonian', pos='set in Libra (氐 region); reached the equator',
      obs=[dict(date='-137-10-01', tol=180, asterism='氐', sky='dusk_west')]),
 dict(id='E43', recs='cn-early-040', d0='-136-10', d1='-136-10', cult='Chinese', pos='northeast (dawn)', obs=[dict(date='-136-10-15', tol=20, sky='dawn_east')]),
 dict(id='E44', recs='cn-early-041', d0='-134-07', d1='-134-07', cult='Chinese', pos='north', obs=[dict(date='-134-07-15', tol=20, dec_range=(25, 90))]),
 dict(id='E45', recs='cn-early-042;west-015', d0='-134-08-31', d1='-134-09-29', cult='Chinese;Roman (Justin)', pos='east (dawn); spanning the sky; 30 d (70 d Justin)',
      obs=[dict(date='-134-09-15', tol=15, sky='dawn_east')]),
 dict(id='E46', recs='cn-early-043', d0='-133-07', d1='-133-07', cult='Chinese', pos='客星 in 房 (nova candidate)', obs=[dict(date='-133-07-15', tol=20, mansion='房')]),
 dict(id='E47', recs='cn-early-044', d0='-134', d1='-117', cult='Chinese', pos='none (summary: Chiyou banner twice in Yuanguang-Yuanshou)', obs=[dict(date='-130-06-30', tol=200)]),
 dict(id='E48', recs='cn-early-045;west-016', d0='-119-02', d1='-119-05', cult='Chinese;Roman (Justin)', pos='east (dawn), spring; 70 d (Justin)',
      obs=[dict(date='-119-04-01', tol=50, sky='dawn_east')]),
 dict(id='E49', recs='cn-early-046;cn-early-047', d0='-118-02', d1='-118-05', cult='Chinese', pos='NE (spring, dawn) then NW (4th month, dusk)',
      obs=[dict(date='-118-03-20', tol=45, sky='dawn_east', label='NE spring'),
           dict(date='-118-05-15', tol=20, sky='dusk_west', label='NW 4th month')], min_ok=1),
 dict(id='E50', recs='cn-early-048;cn-early-049', d0='-109-05-29', d1='-109-10', cult='Chinese', pos='東井 then >10 d later 三台',
      variants=[[dict(date='-109-06-12', tol=15, mansion='井', ra_slop=6, label='井 (5th month)'),
                 dict(date='-109-06-24', tol=15, asterism='三台', label='三台 +12 d')],
                [dict(date='-109-09-01', tol=45, mansion='井', ra_slop=6, label='井 (autumn)'),
                 dict(date='-109-09-13', tol=45, asterism='三台', label='三台 +12 d')]]),
 dict(id='E51', recs='cn-early-050', d0='-109', d1='-104', cult='Chinese', pos='河戍 (南河/北河)',
      obs=[dict(date='-107-01-01', tol=730, ra=113.5, dec=18.0, radius=13.0, frame='j2000', label='河戍')]),
 dict(id='CAL86', recs='cn-early-052;west-018 (calibration, outside era)', d0='-86-08', d1='-86-09', cult='Chinese;Babylonian', pos='east (dawn), 7th month',
      obs=[dict(date='-86-08-25', tol=20, sky='dawn_east')], lit=('1P/Halley', '-86-08-06', 'Yeomans & Kiang 1981; Stephenson et al. 1985')),
 dict(id='E52', recs='cn-early-051', d0='-103', d1='-100', cult='Chinese', pos='招搖 (γ Boo)',
      obs=[dict(date='-102-01-01', tol=730, asterism='招搖')]),
]

# ---------------------------------------------------------------- candidates
def yr_of(s):
    s = s.strip(); neg = s.startswith('-'); return (-1 if neg else 1) * int(s.lstrip('+-').split('-')[0])

def load_candidates():
    cands = []
    for r in csv.DictReader(open(ORB + 'predicted_returns.csv', encoding='utf-8')):
        if r['name'].startswith(('1P/', '109P/', '12P/', '55P/')):
            continue
        try:
            lo, hi = J(r['win_3sig_lo']), J(r['win_3sig_hi'])
        except Exception:
            continue
        if yr_of(r['win_3sig_lo']) > -95:
            continue
        base = load_comet(r['name'])
        c = dict(base)
        orient = 'modern elements'
        if r['nbody_q'] and r['nbody_P_osc_y']:
            q = float(r['nbody_q']); P = float(r['nbody_P_osc_y'])
            a = P ** (2 / 3)
            e = 1 - q / a if a > q else base['e']
            c.update(q=q, e=e, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
            orient = 'N-body osculating (predicted_returns)'
        c['M1'] = float(r['M1']) if r['M1'] else 6.0
        cands.append(dict(comet=c, name=r['name'], n=int(r['n_back']), lo=lo, hi=hi,
                          Tn=r['T_nbody'], naked=r['naked_eye'], orient=orient, kind='LPC'))
    # periodic comets: N-body passages (no NG). Halley before -239: no-NG T diverges
    # (-475 vs true -465), so windows are centred on literature T where known.
    P = json.load(open(PASS))
    halley_lit = {-1057: '-1057-12-01', -613: '-613-07-01', -465: '-465-07-18', -390: '-390-09-14', -314: '-314-09-08',
                  -239: '-239-05-25', -163: '-163-11-12', -539: '-539-05-10', -687: '-687-07-01', -762: '-762-07-01',
                  -836: '-836-07-01', -911: '-911-07-01', -986: '-986-07-01'}
    for name, plist in P.items():
        base = load_comet(name)
        for k, p in enumerate(plist):
            if p['T'] > J('-80-01-01'):
                continue
            c = dict(base); c.update(q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'])
            nb = k + 1
            half = 365.25 * (1.0 + 0.005 * nb * (base['per_y'] or 70))
            Tc = p['T']
            if name.startswith('1P'):
                # map the k-th no-NG passage (from -86 backwards) to the k-th literature T
                # (Y&K 1981 for -86..-465; -539..-1057 approximate) and use +-2 yr
                pre = [q for q in plist if q['T'] < J('-80-01-01')]
                lit_seq = [-86, -163, -239, -314, -390, -465, -539, -613, -687, -762, -836, -911, -986, -1057]
                idx = [id(q) for q in pre].index(id(p)) if p in pre else None
                if idx is not None and idx < len(lit_seq):
                    yy = lit_seq[idx]
                    Tc = J(halley_lit.get(yy, f'{yy}-07-01') if yy != -86 else '-86-08-06'); half = 2.0 * 365.25
            cands.append(dict(comet=c, name=name, n=nb, lo=Tc - half, hi=Tc + half,
                              Tn=p['T_str'], naked='periodic', orient='N-body osculating (no NG)', kind='periodic'))
    return cands

# ---------------------------------------------------------------- matching
def mkobs(spec):
    s = dict(spec); tol = s.pop('tol', 0)
    step = 1.0 if tol <= 30 else (3.0 if tol <= 100 else (5.0 if tol <= 300 else 8.0))
    if tol and tol < 1: step = 0.25
    return Observation(date_tol_days=tol, date_step=step, **s)

def vis_days(c, Tb, mag_limit=4.0):
    days = np.arange(Tb - 200, Tb + 200, 1.0)
    n = 0
    for d in days:
        g = astro.comet_geometry(c['q'], c['e'], c['i'], c['om'], c['w'], np.array([Tb]), float(astro.ut_to_tt(d)))
        m = astro.comet_magnitude(c.get('M1') or 6, g['r'], g['delta'])
        if m[0] <= mag_limit and g['elong'][0] >= 15: n += 1
    return n

def run_event(ev, cands, verbose=False):
    # date span of event
    def span(s, end=False):
        parts = s.lstrip('-').split('-'); y = yr_of(s)
        if len(parts) == 1: return J(f'{y}-12-31') if end else J(f'{y}-01-01')
        if len(parts) == 2: return J(f'{y}-{parts[1]}-28') if end else J(f'{y}-{parts[1]}-01')
        return J(s)
    e0, e1 = span(ev['d0']), span(ev['d1'], True)
    Tlo, Thi = e0 - 365.25, e1 + 365.25
    variants = ev.get('variants') or [ev['obs']]
    rows = []
    for cd in cands:
        lo, hi = max(Tlo, cd['lo']), min(Thi, cd['hi'])
        if hi <= lo:
            continue
        wlen = cd['hi'] - cd['lo']
        best = None
        for vi, var in enumerate(variants):
            obs = [mkobs(o) for o in var]
            n = len(obs)
            mo = ev.get('min_ok') or n
            res = scan(cd['comet'], obs, lo, hi, step=2.0, min_ok=mo, max_solutions=50)
            if not res['n_solutions']:
                continue
            frac = res['mask'].sum() * 2.0 / wlen
            ok_T = res['T'][res['mask']]
            # refine best 3 intervals
            ref = []
            for s in res['solutions'][:3]:
                r2 = scan(cd['comet'], obs, s['T_start'] - 3, s['T_end'] + 3, step=0.25, min_ok=mo)
                ref += r2['solutions']
            if not ref:
                continue
            ref.sort(key=lambda s: (-s['n_ok'], s['total_sep']))
            sb = ref[0]
            cand = dict(var=vi, n=n, sol=sb, frac=frac, Tmin=ok_T.min(), Tmax=ok_T.max(), nint=res['n_solutions'])
            if best is None or (sb['n_ok'], -frac) > (best['sol']['n_ok'], -best['frac']):
                best = cand
        if best is None:
            continue
        sb = best['sol']
        peak = min(o['mag'] for o in sb['obs'])
        vd = vis_days(cd['comet'], sb['T_best'])
        posdesc = '; '.join(f"{o['label']}: RA {o['ra_date']:.0f} Dec {o['dec_date']:+.0f} {o['mansion'][0]}{o['mansion'][1]:.0f} m{o['mag']:.1f} el{o['elong']:.0f}" for o in sb['obs'])
        rows.append(dict(comet=cd['name'], return_n=cd['n'], T_best=sb['T_best_str'],
                         T_range_fit=f"{astro.fmt_jd(best['Tmin'])}..{astro.fmt_jd(best['Tmax'])} ({best['nint']} intervals)",
                         n_obs_ok=sb['n_ok'], n_obs_total=best['n'], window_fraction=round(best['frac'], 4),
                         peak_mag=round(peak, 1), vis_days=vd, kind=cd['kind'], naked=cd['naked'],
                         orient=cd['orient'], Tn=cd['Tn'], variant=best['var'], posdesc=posdesc,
                         failed=';'.join(sb['failed'])))
        if verbose:
            print(ev['id'], cd['name'], cd['n'], sb['T_best_str'], sb['n_ok'], '/', best['n'], 'frac', round(best['frac'], 4), 'peak', round(peak, 1), 'vis', vd, '|', posdesc, flush=True)
    return rows

FIELDS = ['event_id', 'record_ids', 'date_first', 'date_last', 'cultures', 'positions_used', 'comet', 'return_n', 'T_best',
          'T_range_fit', 'n_obs_ok', 'n_obs_total', 'window_fraction', 'peak_mag', 'classification', 'literature_ref', 'notes']

def main():
    sel = sys.argv[1:]
    cands = load_candidates()
    print('candidates', len(cands), flush=True)
    allrows = {}
    t0 = time.time()
    for ev in EVENTS:
        if sel and ev['id'] not in sel:
            continue
        t1 = time.time()
        rows = run_event(ev, cands, verbose=True)
        allrows[ev['id']] = rows
        print(f"## {ev['id']} {ev['d0']} fits={len(rows)} {time.time()-t1:.0f}s", flush=True)
    json.dump(allrows, open(OUTDIR + 'code/match-pre-100bc_raw' + ('_sel' if sel else '') + '.json', 'w'), ensure_ascii=False, indent=1)
    print('total', round(time.time() - t0), 's')

if __name__ == '__main__':
    main()
