"""match-1500-1599: classify code/match-1500-1599_raw_refined.json -> matches/match-1500-1599.csv
(run: python3 -I match-1500-1599_classify.py). Re-uses event + candidate definitions from match-1500-1599_run.py (no scan).
Steps per fit row: (1) re-evaluate every observation at T_best and drop the fit if any satisfied positional observation
has max altitude 90-|lat-dec| < 10 deg at the site (mansion tests constrain RA only); (2) classify:
 KNOWN-CONFIRMED  = fitted comet is the literature identification;
 NEW-CANDIDATE    = fits, no literature link to that comet; strength STRONG only if >= 3 independent positional
                    observations (mansion/asterism/RA/Dec on distinct dates) fit, else WEAK (first token of notes);
 KNOWN-CONTRADICTED = literature identification is a comet of our set that does not fit;
 UNMATCHED        = no surviving fit.
"""
import csv, json, sys, os, math
import numpy as np
BASE = "/mnt/project-files/comets"
src = open(BASE + "/matches/code/match-1500-1599_run.py", encoding="utf-8").read()
ns = {"__name__": "m15"}
exec(compile(src.split("# ---------- scan")[0], "match-1500-1599_run.py", "exec"), ns)   # recs, EV, cands (cwd -> orbits/code)
match = ns["match"]; astro = ns["astro"]
EV = {e[0]: e for e in ns["EV"]}
cands = ns["cands"]
raw = json.load(open(BASE + "/matches/code/match-1500-1599_raw_refined.json", encoding="utf-8"))
cols = "event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes".split(",")

def find_cand(name, n):
    for cd in cands:
        if cd["c"]["name"] == name and (str(cd["n"]) == str(n) or str(cd.get("key", "")) == str(n)):
            return cd
LIT_IN_SET = {"E1500": "C/1861 J1", "E1531": "1P/Halley"}   # literature ids that are comets of our orbit set
out, dropped = [], []
for r in raw["rows"]:
    r = {k: r.get(k, "") for k in cols}
    ev = EV[r["event_id"]]
    if r["classification"] == "UNMATCHED":
        out.append(r); continue
    cd = find_cand(r["comet"], r["return_n"])
    T = astro.parse_date(r["T_best"].lstrip("+"))
    low = []
    for o in ev[2]:
        if not (o.mansion or o.asterism or o.ra_range or o.dec_range): continue
        e = match.evaluate_obs(cd["c"], o, np.array([T]))
        dec = float(e["dec_date"][0]); maxalt = 90 - abs(o.lat - dec)
        if bool(e["ok"][0]) and maxalt < 10: low.append(f"{o.label} dec {dec:+.0f} maxalt {maxalt:.0f}")
    if low:
        dropped.append(f"{r['event_id']} {r['comet']}: " + "; ".join(low)); continue
    npos_ok = int(r["notes"].split("npos_ok=")[1].split(";")[0])
    lit = LIT_IN_SET.get(r["event_id"])
    if lit and r["comet"].startswith(lit):
        r["classification"] = "KNOWN-CONFIRMED"
    else:
        r["classification"] = "NEW-CANDIDATE"
        st = "STRONG" if npos_ok >= 3 else "WEAK"
        extra = ""
        if lit: extra = f" Event is identified with {lit}, which fits; this alternative is not credible."
        elif r["literature_ref"]: extra = f" Event has its own designation ({r['literature_ref']}) with no orbit in elements.csv; a fit would imply it is a return of {r['comet'].split(' (')[0]}."
        r["notes"] = f"{st} ({npos_ok} positional obs fit).{extra} " + r["notes"]
    out.append(r)
# events whose literature comet of our set does not fit / all fits dropped
for eid, ev in EV.items():
    rows_e = [o for o in out if o["event_id"] == eid]
    if not rows_e:
        base = next(x for x in raw["rows"] if x["event_id"] == eid)
        u = {k: base.get(k, "") for k in cols}
        u.update(comet="", return_n="", T_best="", T_range_fit="", n_obs_ok=0, window_fraction="", peak_mag="", classification="UNMATCHED",
                 notes="all fits rejected: object below 10 deg max altitude at the site. " )
        out.append(u)
    lit = LIT_IN_SET.get(eid)
    if lit and not any(o["comet"].startswith(lit) for o in out if o["event_id"] == eid):
        base = next(x for x in raw["rows"] if x["event_id"] == eid)
        u = {k: base.get(k, "") for k in cols}
        u.update(comet=lit, classification="KNOWN-CONTRADICTED", notes="literature comet scanned but does not fit")
        out.append(u)
order = {e: i for i, e in enumerate(EV)}
out.sort(key=lambda r: (order[r["event_id"]], r["classification"] != "KNOWN-CONFIRMED", r["comet"]))
with open(BASE + "/matches/match-1500-1599.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
print(len(out), "rows;", len(dropped), "dropped by altitude filter"); print("\n".join(dropped))
import collections
print(collections.Counter(r["classification"] + ("/" + r["notes"].split(" ")[0] if r["classification"] == "NEW-CANDIDATE" else "") for r in out))
