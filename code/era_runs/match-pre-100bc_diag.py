"""Diagnostics for match-pre-100bc: Halley CAL86 calibration and E36/E38/E40 near misses.
Run: python3 match-pre-100bc_diag.py"""
import sys, os, json
sys.path.insert(0, '/mnt/project-files/comets/orbits/code'); os.chdir('/mnt/project-files/comets/orbits/code')
import numpy as np, astro
from match import Observation, load_comet, evaluate_obs
P = json.load(open('/mnt/project-files/comets/matches/code/match-pre-100bc_periodic_passages.json'))
J = astro.parse_date
H = load_comet('1P/Halley')
for p in P['1P/Halley']:
    if -300 < (p['T'] - 2451545) / 365.25 + 2000 < -50: print('passage', p['T_str'], round(p['q'], 3))
def halley_at(Tstr):
    c = dict(H); best = min(P['1P/Halley'], key=lambda p: abs(p['T'] - J(Tstr)))
    c.update(q=best['q'], e=best['e'], i=best['i'], om=best['om'], w=best['w']); return c
c = halley_at('-86-08-06')
for d in ['-86-08-01', '-86-08-10', '-86-08-20', '-86-08-25', '-86-09-05', '-86-09-15']:
    for sky in ['dawn_east', 'dusk_west', None]:
        r = evaluate_obs(c, Observation(date=d, sky=sky), np.array([J('-86-08-06')]))
        print('CAL86 T=-86-08-06', d, sky, 'ok', bool(r['ok'][0]), 'mag %.1f el %.0f RA %.0f Dec %+.0f sky_ok %s' % (float(r['mag'][0]), float(r['elong'][0]), float(r['ra_date'][0]), float(r['dec_date'][0]), bool(r['sky_ok'][0])))
