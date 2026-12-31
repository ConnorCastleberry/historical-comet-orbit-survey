"""Matching for the records whose dates were corrected by match-fixdates.
Run from orbits/code:  cd /mnt/project-files/comets/orbits/code && python3 ../../matches/code/match-fixdates_match.py
Writes /mnt/project-files/comets/matches/match-fixdates.csv
"""
import csv, sys, os, time, math
sys.path.insert(0, os.getcwd())
import numpy as np
import astro
from match import Observation as O, scan, load_comet, comet_for_return

PR = list(csv.DictReader(open('../predicted_returns.csv', encoding='utf-8-sig')))
KAIFENG = dict(lat=34.8, lon=114.3); HANGZHOU = dict(lat=30.25, lon=120.2)
KAESONG = dict(lat=37.97, lon=126.55); DAMASCUS = dict(lat=33.5, lon=36.3)
BAGHDAD = dict(lat=33.3, lon=44.4); KONYA = dict(lat=37.9, lon=32.5); HANSEONG = dict(lat=37.57, lon=126.98)
NOVGOROD = dict(lat=58.5, lon=31.3); KYOTO = dict(lat=35.0, lon=135.8)

def leo_ra():  # 'first part of Leo' (tropical lambda 120-130 deg, beta~0) -> RA of date approx
    eps = 23.5
    out = []
    for lam in (120, 130):
        l = math.radians(lam); e = math.radians(eps)
        out.append(math.degrees(math.atan2(math.sin(l) * math.cos(e), math.cos(l))) % 360)
    return tuple(out)

EVENTS = {
 'FD-1041': dict(records='korea-japan-074;korea-japan-075;cn-song-040', cultures='Korean;Chinese',
    first='1041-09-01', last='1041-11-30', lit='C/1963 R1 (Pereyra) proposed (Hasegawa & Nakano 2001; Sekanina 2025): 1041 Aug 4+-4',
    obs=[O('1041-09-01', mansion='星', sky='dawn_east', label='cn-song-040 Xing, E', **KAIFENG),
         O('1041-09-13', sky='dawn_east', date_tol_days=14, date_step=2, label='korea-074 E lunar m8 (fixed date)', **KAESONG),
         O('1041-11-11', sky='dawn_east', date_tol_days=14, date_step=2, label='korea-075 E lunar m10 (fixed date)', **KAESONG)],
    min_ok=2, positions='cn-song-040 mansion 星 dawn E; korea-074 dawn E (1041-09 +-14d); korea-075 dawn E (1041-11 +-14d)'),
 'FD-1051': dict(records='west-100', cultures='Arabic (Baghdad)', first='1051-06-19', last='1051-06-19', lit='',
    obs=[O('1051-06-19', local_hour=16.0, mag_limit=-4.0, min_elong=10, label='west-100 Baghdad daytime (asr) brighter than Sun?!', **BAGHDAD)],
    min_ok=1, positions='west-100: no position; daytime visibility (mag<-4)'),
 'FD-1264': dict(records='india-tibet-012;cn-song-124;cn-song-125;cn-song-126;cn-song-127;korea-japan-131..134;west-119;persian-ottoman-other-012..014;rus-slavic-015;rus-slavic-016',
    cultures='Mughal-Persian;Chinese;Korean;Arabic;Persian;Rus', first='1264-07-03', last='1264-10-05',
    lit='C/1264 N1 (no orbit in elements.csv; C/1264=C/1556 D1 link disputed/refuted)',
    obs=[O('1264-07-26', mansion='柳', sky='dawn_east', label='cn-song-125 Liu', **HANGZHOU),
         O('1264-07-31', mansion='鬼', label='cn-song-125 Gui', **HANGZHOU),
         O('1264-08-02', mansion='井', label='cn-song-125 Jing', **HANGZHOU),
         O('1264-08-19', mansion='參', label='cn-song-125 Shen', **HANGZHOU),
         O('1264-08-10', ra=84.0 + 7.0, dec=10.0, radius=9.0, sky='dawn_east', date_tol_days=15, date_step=3, label='west-119 a spear E of al-Haqa', **DAMASCUS),
         O('1264-07-20', ra_range=leo_ra(), date_tol_days=17, date_step=3, label='india-tibet-012/pers-012 Sun in Leo / first part of Leo (taken as comet in Leo)', **KONYA)],
    min_ok=5, positions='cn-song-125 dated mansions 柳/鬼/井/參; west-119 RA~91 Dec+10 r9 dawn E; Leo (pers-012) loose'),
 'FD-1401': dict(records='india-tibet-013', cultures='Mughal-Persian (Timurid tradition)', first='1400-08-22', last='1401-08-11',
    lit='record itself identifies C/1402 D1 (=804 AH); C/1743 X1 = C/1402 D1 proposed (Meyer & Kronk 2025), not in elements.csv',
    obs=[O('1401-02-15', date_tol_days=175, date_step=5, mag_limit=2.0, label='india-tibet-013 803 AH, zenith over Rum', **KONYA)],
    min_ok=1, positions='no position; any date in 803 AH; mag<2'),
 'FD-1402': dict(records='india-tibet-013(as 804 AH);korea-japan-192..195;persian-ottoman-other-016;persian-ottoman-other-017;rus-slavic-025..027',
    cultures='Mughal-Persian;Japanese;Korean;Ottoman;Rus', first='1402-01-17', last='1402-03-19',
    lit='C/1402 D1 (no orbit in elements.csv); C/1743 X1 proposed predecessor-return link (Meyer & Kronk 2025, disputed)',
    obs=[O('1402-02-20', mansion='奎', label='korea-193 east of Kui', du=10, du_tol=8, **HANSEONG),
         O('1402-02-10', sky='dusk_west', date_tol_days=10, date_step=2, label='rus-027 / korea-192 evening W', **NOVGOROD),
         O('1402-03-12', sky='dusk_west', date_tol_days=6, date_step=2, label='rus-026 evening, March', **NOVGOROD)],
    min_ok=2, positions='korea-193 奎 (east part); dusk W Feb; dusk March'),
}

# --- added in resumed run (2026-12-15 ~12:00 UTC): events whose dates were fixed/refined in date_fixes.csv
XIANYANG = dict(lat=34.35, lon=108.7); CHANGAN = dict(lat=34.3, lon=108.9); PINGCHENG = dict(lat=40.1, lon=113.3)
ZHONGDU = dict(lat=39.9, lon=116.4)
EVENTS.pop('FD-1401', None)   # india-tibet-013 re-dated to Feb-Mar 1402 (804 AH) -> part of FD-1402
EVENTS.update({
 'FD-0233': dict(records='cn-early-024', cultures='Chinese (Qin)', first='-0234-12-22', last='-0233-01-19', lit='',
    obs=[O('-0233-01-05', sky='dawn_east', date_tol_days=14, date_step=2, label='cn-early-024 E, lunar m1 (fixed date)', **XIANYANG)],
    min_ok=1, positions='cn-early-024 seen in the east (dawn assumed), lunar m1 = -234-12-22..-233-01-19'),
 'FD-0153': dict(records='cn-early-031', cultures='Chinese (Han)', first='-0153-02-27', last='-0153-02-27', lit='',
    obs=[O('-0153-02-27', sky='dusk_west', label='cn-early-031 changxing in W (refined day)', **CHANGAN)],
    min_ok=1, positions='cn-early-031 dusk W on -153-02-27'),
 'FD-0458': dict(records='cn-medieval-094', cultures='Chinese (N. Wei)', first='0458-11-22', last='0458-12-20', lit='',
    obs=[O('0458-12-06', mansion='奎', date_tol_days=14, date_step=2, label='cn-medieval-094 changxing in Kui (fixed month)', **PINGCHENG)],
    min_ok=1, positions='cn-medieval-094 奎, lunar m11 = 458-11-22..12-20'),
 'FD-1210': dict(records='cn-song-107', cultures='Chinese (Jin)', first='1210-02-26', last='1210-03-26', lit='',
    obs=[O('1210-03-11', asterism='紫微', date_tol_days=15, date_step=2, label='cn-song-107 kexing entered Ziwei (fixed month)', **ZHONGDU)],
    min_ok=1, positions='cn-song-107 紫微 in lunar m2 = 1210-02-26..03-26'),
 'FD-1221': dict(records='korea-japan-116', cultures='Korean', first='1220-12-27', last='1221-01-24', lit='',
    obs=[O('1221-01-10', asterism='北斗', date_tol_days=14, date_step=2, label='korea-japan-116 at Beidou (fixed month)', **KAESONG)],
    min_ok=1, positions='korea-japan-116 北斗 in lunar m12 = 1220-12-27..1221-01-24'),
 'FD-1579': dict(records='korea-japan-349', cultures='Korean', first='1579-09-21', last='1579-10-19', lit='',
    obs=[O('1579-10-05', mansion='箕', date_tol_days=14, date_step=2, label='korea-japan-349 between Ji and Wei (fixed month; 箕 used)', **HANSEONG)],
    min_ok=1, positions='korea-japan-349 箕/尾 in lunar m9 = 1579-09-21..10-19 (Gregorian)'),
})
EVENTS['FD-1402']['records'] = 'india-tibet-013(803 AH as written; re-dated 1402-02/03);korea-japan-192..195;persian-ottoman-other-016;persian-ottoman-other-017;rus-slavic-025..027'

def comet_from_return(row):
    c = load_comet(row['name'])
    if row.get('nbody_q'):
        c = dict(c); c.update(q=float(row['nbody_q']), i=float(row['nbody_i']), om=float(row['nbody_om']), w=float(row['nbody_w']))
    return c

def main():
    out = []; t0 = time.time(); logs = []
    for eid, ev in EVENTS.items():
        a = astro.parse_date(ev['first']); b = astro.parse_date(ev['last'])
        cands = []
        for r in PR:
            if not r['win_3sig_lo'] or 'before' in r['T_nbody']: continue
            try: lo, hi = astro.parse_date(r['win_3sig_lo']), astro.parse_date(r['win_3sig_hi'])
            except Exception: continue
            if lo - 365 <= b and hi + 365 >= a:
                cands.append(('nb', r, lo, hi))
        # periodic comets: N-body orientation (only if a passage is near)
        for name, P in [('1P/Halley', 76.0), ('109P/Swift-Tuttle', 133.3), ('55P/Tempel-Tuttle', 33.2), ('12P/Pons-Brooks', 71.0)]:
            c0 = load_comet(name)
            n = round((c0['tp'] - a) / (P * 365.25)); Tapprox = c0['tp'] - n * P * 365.25
            if abs(Tapprox - a) < 3 * 365:   # within the drift of a crude n*P estimate -> integrate
                cands.append(('per', dict(name=name, n_back=str(n)), Tapprox - 3 * 365, Tapprox + 3 * 365))
        for kind, r, lo, hi in cands:
            if kind == 'nb':
                c = comet_from_return(r)
            else:
                c = comet_for_return(load_comet(r.get('Name') or r.get('name')), a)
                lo = c['T_nbody'] - 400; hi = c['T_nbody'] + 400
                r = dict(r, m_best='')
            Tlo = max(lo, a - 400); Thi = min(hi, b + 400)
            if Thi <= Tlo: continue
            res = scan(c, ev['obs'], Tlo, Thi, step=2.0, min_ok=ev['min_ok'])
            if not res['solutions']: continue
            res = scan(c, ev['obs'], Tlo, Thi, step=0.25, min_ok=ev['min_ok'])
            if not res['solutions']: continue
            okT = res['mask'].sum() * 0.25
            wfrac = okT / max(hi - lo, 1.0)
            s = res['solutions'][0]
            mags = [o['mag'] for o in s['obs']]
            out.append(dict(event_id=eid, record_ids=ev['records'], date_first=ev['first'], date_last=ev['last'],
                cultures=ev['cultures'], positions_used=ev['positions'], comet=r.get('Name') or r.get('name'), return_n=r['n_back'],
                T_best=s['T_best_str'], T_range_fit=f"{astro.fmt_jd(res['T'][res['mask']].min())}..{astro.fmt_jd(res['T'][res['mask']].max())}",
                n_obs_ok=s['n_ok'], n_obs_total=len(ev['obs']), window_fraction=f'{wfrac:.4f}', peak_mag=f'{min(mags):.1f}',
                classification='', literature_ref=ev['lit'],
                notes=f"{len(res['solutions'])} T-intervals; failed: {','.join(s['failed']) or '-'}; " +
                      '; '.join(f"{o['label'].split(' ')[0]} RA{o['ra_date']:.0f} Dec{o['dec_date']:+.0f} m{o['mag']:.1f} el{o['elong']:.0f} D{o['delta']:.2f}" for o in s['obs'])))
            logs.append(f"{eid} {r.get('Name') or r.get('name')} n={r['n_back']} T {astro.fmt_jd(Tlo)}..{astro.fmt_jd(Thi)}: {len(res['solutions'])} sol, best {s['T_best_str']} ok {s['n_ok']}/{len(ev['obs'])} frac {wfrac:.4f}")
        if not any(o['event_id'] == eid for o in out):
            out.append(dict(event_id=eid, record_ids=ev['records'], date_first=ev['first'], date_last=ev['last'],
                cultures=ev['cultures'], positions_used=ev['positions'], comet='', return_n='', T_best='', T_range_fit='',
                n_obs_ok='', n_obs_total=len(ev['obs']), window_fraction='', peak_mag='', classification='UNMATCHED',
                literature_ref=ev['lit'], notes=f'{len(cands)} candidate returns scanned, none fits (min_ok={ev["min_ok"]})'))
        logs.append(f"{eid}: {len(cands)} candidates scanned, {time.time()-t0:.0f}s elapsed")
        print(logs[-1], flush=True)
    cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
    with open('/tmp/match-fixdates_raw.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
    open('/tmp/match-fixdates_scanlog.txt', 'w').write('\n'.join(logs))

if __name__ == '__main__':
    main()
