"""N-body passages of periodic comets 1P,109P,55P,12P back to -110 (cache for match-100bc-99)."""
import sys, os, json, time
OC = "/mnt/project-files/comets/orbits/code"
sys.path.insert(0, OC); os.chdir(OC)
import astro, nbody
from match import load_comet
out = {}
for name, mp in [("1P/Halley", 40), ("109P/Swift-Tuttle", 25), ("12P/Pons-Brooks", 40), ("55P/Tempel-Tuttle", 70)]:
    t0 = time.time()
    c = load_comet(name)
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c.get("epoch") or c["tp"])
    res = nbody.integrate_back(el, astro.jd_from_calendar(-110, 1, 1), max_passages=mp)[0]
    out[c["name"]] = [dict(p, T_str=astro.fmt_jd(p["T"], True)) for p in res]
    print(c["name"], "%.0fs" % (time.time() - t0), [p["T_str"] for p in out[c["name"]] if -110 <= int(p["T_str"][:5]) <= 110], flush=True)
    json.dump(out, open("/mnt/project-files/comets/matches/code/match-100bc-99_periodic_passages.json", "w"), indent=1)
