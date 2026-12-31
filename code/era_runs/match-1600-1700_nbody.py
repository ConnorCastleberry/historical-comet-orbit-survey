"""N-body osculating orientations for periodic comets' 1600-1700 returns (cached to JSON)."""
import sys, os, json, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import match, astro
OUT = '/mnt/project-files/comets/matches/code/match-1600-1700_nbody.json'
targets = [("1P/Halley", "1607-10-27"), ("1P/Halley", "1682-09-15"),
           ("55P/Tempel-Tuttle", "1699-10-01"), ("12P/Pons-Brooks", "1670-06-01"),
           ("109P/Swift-Tuttle", "1610-02-07")]
res = {}
for name, T in targets:
    t0 = time.time()
    c = match.comet_for_return(match.load_comet(name), T, max_passages=12)
    res[f"{name}|{T}"] = {k: c[k] for k in ("name", "q", "e", "i", "om", "w", "M1")} | {"T_nbody": c.get("T_nbody"), "T_nbody_str": astro.fmt_jd(c["T_nbody"], True) if c.get("T_nbody") else None}
    print(name, T, res[f"{name}|{T}"], f"{time.time()-t0:.0f}s", flush=True)
json.dump(res, open(OUT, "w"), indent=1, ensure_ascii=False)
