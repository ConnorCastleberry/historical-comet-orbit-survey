# One backward N-body integration per periodic comet to 1050 AD; saves all passages (JSON).
import sys, json, time, os
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import match, nbody, astro
out = {}
for name in ["1P/Halley", "109P/Swift-Tuttle", "55P/Tempel-Tuttle", "12P/Pons-Brooks"]:
    t0 = time.time()
    c = match.load_comet(name)
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c.get("epoch") or c["tp"])
    res = nbody.integrate_back(el, astro.parse_date("1050-01-01"), max_passages=60)[0]
    out[name] = [dict(p, T_str=astro.fmt_jd(p["T"], True)) for p in res]
    print(name, round(time.time()-t0,1), "s", [p["T_str"] for p in out[name] if 1040 < float(p["T_str"].lstrip('+')[:4].strip('-') or 0) < 1260], flush=True)
json.dump(out, open('/mnt/project-files/comets/matches/code/match-1100-1199_periodic_passages.json', 'w'), indent=1, default=float)
