# One backward N-body run per periodic comet (1P,109P,55P,12P) down to 870 AD;
# caches all passages so comet_for_return need not be called repeatedly.
import sys, json, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import os; os.chdir('/mnt/project-files/comets/orbits/code')
import astro, nbody
from match import load_comet
out = {}
for name in ["1P/Halley", "109P/Swift-Tuttle", "55P/Tempel-Tuttle", "12P/Pons-Brooks"]:
    t0 = time.time()
    c = load_comet(name)
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c.get("epoch") or c["tp"])
    res = nbody.integrate_back(el, astro.jd_from_calendar(870, 1, 1), max_passages=200)[0]
    out[name] = [dict(p, T_str=astro.fmt_jd(p["T"], True)) for p in res]
    print(name, round(time.time() - t0, 1), "s", [p["T_str"] for p in out[name] if p["T"] < astro.jd_from_calendar(1010,1,1)], flush=True)
json.dump(out, open('/mnt/project-files/comets/matches/code/match-900-999_nbody_cache.json', 'w'), indent=1, default=float)
