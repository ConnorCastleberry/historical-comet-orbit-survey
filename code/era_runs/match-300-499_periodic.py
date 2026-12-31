"""Integrate 1P, 12P, 55P, 109P back to ~280 AD once; cache perihelion passages (N-body osculating elements)."""
import sys, json, time
sys.path.insert(0, "/mnt/project-files/comets/orbits/code")
import match, nbody, astro
out = {}
for name in ["1P/Halley", "12P/Pons-Brooks", "55P/Tempel-Tuttle", "109P/Swift-Tuttle"]:
    t0 = time.time()
    c = match.load_comet(name)
    el = dict(q=c["q"], e=c["e"], i=c["i"], om=c["om"], w=c["w"], tp=c["tp"], epoch=c.get("epoch") or c["tp"])
    res = nbody.integrate_back(el, match._to_jd("280-01-01"), max_passages=80)[0]
    out[name] = [dict(p, T_str=astro.fmt_jd(p["T"], True)) for p in res if p["T"] < match._to_jd("520-01-01")]
    print(name, f"{time.time()-t0:.0f}s", [p["T_str"] for p in out[name]], flush=True)
json.dump(out, open("/mnt/project-files/comets/matches/code/match-300-499_periodic_passages.json", "w"), indent=1, default=float)
