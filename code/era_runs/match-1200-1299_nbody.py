# N-body passages (no NG) of 1P, 109P, 55P, 12P near 1190-1310 for match-1200-1299
import sys, json, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import os; os.chdir('/mnt/project-files/comets/orbits/code')
import match, nbody, astro
out = {}
for name in ['1P/Halley', '109P', '55P', '12P']:
    t0 = time.time()
    c = match.load_comet(name)
    el = dict(q=c['q'], e=c['e'], i=c['i'], om=c['om'], w=c['w'], tp=c['tp'], epoch=c.get('epoch') or c['tp'])
    res = nbody.integrate_back(el, astro.parse_date('1180-01-01'), max_passages=40)[0]
    ps = [dict(p, T_str=astro.fmt_jd(p['T'], True)) for p in res if astro.parse_date('1180-01-01') <= p['T'] <= astro.parse_date('1320-01-01')]
    out[c['name']] = ps
    print(c['name'], round(time.time() - t0), 's', [(p['T_str'], round(p['q'], 3), round(p['om'], 1)) for p in ps], flush=True)
json.dump(out, open('/tmp/m1200_nbody.json', 'w'), default=float)
