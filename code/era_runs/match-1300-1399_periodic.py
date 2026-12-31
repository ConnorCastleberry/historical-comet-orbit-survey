"""N-body osculating elements of 1P, 55P, 12P, 109P at their 1295-1405 passages.
Output: matches/code/match-1300-1399_periodic.json (cache, reused by the event matcher)."""
import sys, os, json, time
ORB = "/mnt/project-files/comets/orbits/code/"
sys.path.insert(0, ORB); os.chdir(ORB)
import match, nbody, astro
out = {}
t0 = time.time()
for name in ["1P/Halley", "55P/Tempel-Tuttle", "12P/Pons-Brooks", "109P/Swift-Tuttle"]:
    c = match.load_comet(name)
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c["epoch"])
    res = nbody.integrate_back(el, astro.jd_from_calendar(1290, 1, 1), max_passages=40)[0]
    ps = [dict(p, T_str=astro.fmt_jd(p["T"], True)) for p in res if p["T"] < astro.jd_from_calendar(1410, 1, 1)]
    out[name] = ps
    print(name, [(p["T_str"], round(p["om"], 2)) for p in ps], f"{time.time()-t0:.0f}s", flush=True)
json.dump(out, open("/mnt/project-files/comets/matches/code/match-1300-1399_periodic.json", "w"), indent=1, default=float)
