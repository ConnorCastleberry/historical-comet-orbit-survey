"""Diagnose why Halley 607 (lit T 607-03-15) failed E500-24 in match-500-699_scan.py; also C/1964 L1 ~602."""
import sys, json
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np, astro, match, mansions
from match import Observation as O, diagnose, scan, describe
CHA = (34.3, 108.9)
cache = json.load(open('/mnt/project-files/comets/matches/code/match-500-699_nbody_cache.json'))
p = [p for p in cache['1P/Halley'] if 'T_str' in p and p['T_str'].startswith('+0607')][0]
base = match.load_comet('1P/Halley')
c = dict(base); c.update(q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'], M1=5.5)
def ob(d, **kw):
    kw.setdefault('mag_limit', 4.5); return O(d, lat=CHA[0], lon=CHA[1], **kw)
obs = [ob('0607-02-28', mansion='壁', label='02-28 壁'), ob('0607-03-13', mansion='奎', label='03-13 奎'),
       ob('0607-04-04', sky='dusk_west', label='04-04 W'), ob('0607-06-15', asterism='太微', date_tol_days=10, date_step=2, label='06 太微')]
for T in ['0607-03-15', '0607-03-01', '0607-04-01', '0607-05-11']:
    print('T', T); print(diagnose(c, obs, T))
print('--- day-by-day track for T=607-03-15')
for d in range(-30, 120, 6):
    j = astro.parse_date('0607-03-15') + d
    r = match.evaluate_obs(c, O(j, lat=CHA[0], lon=CHA[1], mag_limit=99), np.array([astro.parse_date('0607-03-15')]))
    print(astro.fmt_jd(j)[:11], 'RA %.1f Dec %.1f m %.1f el %.0f' % (r['ra_date'][0], r['dec_date'][0], r['mag'][0], r['elong'][0]), mansions.ra_to_mansion(r['ra_date'][0], j) if hasattr(mansions,'ra_to_mansion') else '')
res = scan(c, obs, '0606-06-01', '0608-01-01', step=1.0, min_ok=2)
print(describe(res))

print('=== path-only test (asterism sequence, loose dates) for Halley 607 ===')
path = [ob('0607-03-13', mansion='奎', date_tol_days=35, date_step=1, ra_slop=5, label='奎 (03-13, tol 35 d)'),
        ob('0607-04-20', asterism='大陵', date_tol_days=40, date_step=1, asterism_slop=6, mag_limit=6, label='大陵'),
        ob('0607-04-25', asterism='五車', date_tol_days=40, date_step=1, asterism_slop=6, mag_limit=6, label='五車'),
        ob('0607-05-05', asterism='北河', date_tol_days=45, date_step=1, asterism_slop=6, mag_limit=6, label='北河'),
        ob('0607-06-01', asterism='太微', date_tol_days=25, date_step=1, asterism_slop=6, mag_limit=7, label='太微 (by 06-21)')]
res = scan(c, path, '0607-01-01', '0607-07-01', step=1.0, min_ok=5)
print(describe(res))
res4 = scan(c, path, '0607-01-01', '0607-07-01', step=1.0, min_ok=4)
print(describe(res4))
print(diagnose(c, path, '0607-03-15'))
