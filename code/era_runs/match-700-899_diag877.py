"""Why 153P/Ikeya-Zhang does not fit E877 (lit. n=3 ~877): scan visibility for lunar m5 877 with relaxed mag limits."""
import sys, csv
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np, astro, match
from match import Observation as O, scan, describe, load_comet
r = [x for x in csv.DictReader(open('/mnt/project-files/comets/orbits/predicted_returns.csv')) if x['name'].startswith('153P') and x['n_back'] == '3'][0]
c = dict(load_comet('153P/Ikeya-Zhang'))
q = float(r['nbody_q']); P = float(r['nbody_P_osc_y']); a = P ** (2/3)
c.update(q=q, e=1 - q/a, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
print('153P n=3 row: T', r['T_nbody'], 'win', r['win_3sig_lo'], r['win_3sig_hi'], 'M1', c.get('M1'))
for ml in (4.0, 5.0, 6.0):
    obs = [O('877-06-30', lat=34.3, lon=108.9, date_tol_days=15, date_step=1, mag_limit=ml, label=f'877 m5 vis m<={ml}')]
    res = scan(c, obs, '876-06-01', '878-06-01', step=1.0)
    print(f'mag_limit {ml}:', describe(res).splitlines()[0], '|', len(res['solutions']), 'intervals', [ (s['T_start_str'][:11], s['T_end_str'][:11]) for s in res['solutions'][:6]])
