# Integrate periodic comets back to ~480 AD once; cache passages (for orientation + nominal T).
import sys, json, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import astro, nbody, match
out = {}
stop = astro.jd_from_calendar(480, 1, 1)
for name in ["1P/Halley", "109P/Swift-Tuttle", "55P/Tempel-Tuttle", "12P/Pons-Brooks"]:
    c = match.load_comet(name)
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c["epoch"])
    t0 = time.time()
    res = nbody.integrate_back(el, stop, max_passages=60)[0]
    print(name, len(res), 'passages', round(time.time()-t0,1), 's', flush=True)
    out[name] = [dict(p, T_str=astro.fmt_jd(p["T"], True)) for p in res]
    for p in res:
        if p["T"] < astro.jd_from_calendar(720,1,1): print('  ', astro.fmt_jd(p["T"], True), round(p["q"],4), round(p["e"],5), round(p["i"],2), round(p["om"],2), round(p["w"],2))
json.dump(out, open('/mnt/project-files/comets/matches/code/match-500-699_nbody_cache.json', 'w'), indent=1)
