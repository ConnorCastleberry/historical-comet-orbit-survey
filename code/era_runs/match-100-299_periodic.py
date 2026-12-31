"""Integrate 1P, 109P, 55P, 12P back to AD 80 once (N-body, no NG) and cache
osculating elements of every perihelion passage in AD 80-320."""
import sys, json, time, os
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import astro, nbody, match
OUT = '/mnt/project-files/comets/matches/code/match-100-299_periodic_cache.json'
res = {}
for name, maxp in [('1P/Halley', 30), ('109P/Swift-Tuttle', 16), ('12P/Pons-Brooks', 30), ('55P/Tempel-Tuttle', 62)]:
    t0 = time.time()
    c = match.load_comet(name)
    el = dict(q=c['q'], e=c['e'], i=c['i'], om=c['om'], w=c['w'], tp=c['tp'], epoch=c.get('epoch') or c['tp'])
    ps = nbody.integrate_back(el, astro.jd_from_calendar(80, 1, 1), max_passages=maxp)[0]
    keep = [dict(T=p['T'], Tstr=astro.fmt_jd(p['T'], True), q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'])
            for p in ps if astro.jd_from_calendar(80, 1, 1) <= p['T'] <= astro.jd_from_calendar(320, 1, 1)]
    res[name] = keep
    print(name, len(ps), 'passages; oldest', astro.fmt_jd(min(p['T'] for p in ps), True), f'{time.time()-t0:.0f}s', [k['Tstr'] for k in keep], flush=True)
json.dump(res, open(OUT, 'w'), indent=1)
