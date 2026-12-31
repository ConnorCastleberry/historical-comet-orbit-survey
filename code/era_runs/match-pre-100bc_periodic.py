"""N-body backward integration (no NG forces) of 1P, 109P, 12P, 55P to -1100,
saving every perihelion passage (T, q, e, i, om, w) to JSON for pre -100 matching."""
import sys, json, time, os
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
os.chdir('/mnt/project-files/comets/orbits/code')
import astro, nbody
from match import load_comet
OUT = '/mnt/project-files/comets/matches/code/match-pre-100bc_periodic_passages.json'
names = sys.argv[1:] or ['1P/Halley', '109P/Swift-Tuttle', '12P/Pons-Brooks', '55P/Tempel-Tuttle']
stop = astro.jd_from_calendar(-1110, 1, 1)
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
for n in names:
    c = load_comet(n)
    t0 = time.time()
    el = dict(q=c['q'], e=c['e'], i=c['i'], om=c['om'], w=c['w'], tp=c['tp'], epoch=c['epoch'])
    p = nbody.integrate_back(el, stop, max_passages=200)[0]
    for x in p: x['T_str'] = astro.fmt_jd(x['T'], True)
    res[c['name']] = p
    print(n, len(p), 'passages', round(time.time() - t0, 1), 's', flush=True)
    json.dump(res, open(OUT, 'w'), indent=1)
