"""Cache N-body perihelion passages (no NG forces) of 1P, 109P, 55P, 12P back to 680 AD."""
import sys, json, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import os; os.chdir('/mnt/project-files/comets/orbits/code')
import astro, nbody
from match import load_comet
out = {}
for name in sys.argv[1:]:
    c = load_comet(name)
    el = dict(q=c['q'], e=c['e'], i=c['i'], om=c['om'], w=c['w'], tp=c['tp'], epoch=c.get('epoch') or c['tp'])
    t0 = time.time()
    res = nbody.integrate_back(el, astro.jd_from_calendar(680, 1, 1), max_passages=80)[0]
    out[c['name']] = [dict(p, T_str=astro.fmt_jd(p['T'], True)) for p in res]
    print(c['name'], 'runtime %.0f s' % (time.time() - t0), len(res), flush=True)
    for p in res:
        if p['T'] < astro.jd_from_calendar(920, 1, 1):
            print('  ', astro.fmt_jd(p['T'], True), round(p['q'], 4), round(p['e'], 5), round(p['i'], 2), round(p['om'], 2), round(p['w'], 2), flush=True)
    json.dump(out, open('/mnt/project-files/comets/matches/code/match-700-899_nbody_%s.json' % name.split('/')[0], 'w'), indent=1)
