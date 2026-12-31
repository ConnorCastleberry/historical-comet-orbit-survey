"""Run the record-to-orbit matching for records dated 1300-1399 (agent match-1300-1399).
Usage: python3 -I match-1300-1399_run.py  [event_id ...]
Writes matches/match-1300-1399.csv and matches/code/match-1300-1399_raw.json
"""
import sys, os, csv, json, math, time
HERE = "/mnt/project-files/comets/matches/code/"
ORB = "/mnt/project-files/comets/orbits/"
sys.path.insert(0, ORB + "code/"); sys.path.insert(0, HERE)
os.chdir(ORB + "code/")
import numpy as np
import astro, match
import importlib.util
spec = importlib.util.spec_from_file_location("evdef", HERE + "match-1300-1399_events.py")
evdef = importlib.util.module_from_spec(spec); spec.loader.exec_module(evdef)

OUT_CSV = "/mnt/project-files/comets/matches/match-1300-1399.csv"
RAW = HERE + "match-1300-1399_raw.json"
COARSE, FINE = 2.0, 0.25
PERIODIC = ["1P/Halley", "55P/Tempel-Tuttle", "12P/Pons-Brooks", "109P/Swift-Tuttle"]


def pdate(s):
    s = s.strip().lstrip("+")
    if not s or s.startswith("before"):
        return None
    return astro.parse_date(s)


def candidates():
    """Long-period comets: one entry per (comet, n_back) with N-body orientation."""
    out = []
    for r in csv.DictReader(open(ORB + "predicted_returns.csv", encoding="utf-8")):
        if r["name"] in PERIODIC:
            continue
        lo, hi = pdate(r["win_3sig_lo"]), pdate(r["win_3sig_hi"])
        if lo is None or hi is None or not r["nbody_q"]:
            continue
        q = float(r["nbody_q"]); P = float(r["nbody_P_osc_y"])
        a = P ** (2 / 3); e = 1 - q / a
        out.append(dict(name=r["name"], n=int(r["n_back"]), q=q, e=e, i=float(r["nbody_i"]),
                        om=float(r["nbody_om"]), w=float(r["nbody_w"]), tp=float(r["T_nbody_jd"]),
                        M1=float(r["M1"] or 6), M1_source=r["M1_source"], lo=lo, hi=hi,
                        T_nom=float(r["T_nbody_jd"]), naked_eye=r["naked_eye"]))
    per = json.load(open(HERE + "match-1300-1399_periodic.json"))
    for name, ps in per.items():
        c0 = match.load_comet(name)
        P = c0["per_y"] * 365.25
        for p in ps:
            n = round((c0["tp"] - p["T"]) / P)
            half = 0.005 * n * P
            out.append(dict(name=name, n=n, q=p["q"], e=p["e"], i=p["i"], om=p["om"], w=p["w"], tp=p["T"],
                            M1=c0["M1"], M1_source="literature_approx", lo=p["T"] - half, hi=p["T"] + half,
                            T_nom=p["T"], naked_eye="periodic"))
    return out


def vis_span(c, T, jd_first, jd_last, lat=35.0):
    """Days around the event with m<=5 and elongation>=20 at perihelion T (contiguous span
    containing or nearest the first sighting)."""
    days = np.arange(jd_first - 200, jd_last + 200, 1.0)
    vis = np.zeros(len(days), bool); mags = np.zeros(len(days))
    for k, d in enumerate(days):
        g = astro.comet_geometry(c["q"], c["e"], c["i"], c["om"], c["w"], np.array([T]), float(astro.ut_to_tt(d)))
        m = astro.comet_magnitude(c["M1"], g["r"], g["delta"])[0]
        mags[k] = m; vis[k] = (m <= 5.0) and (g["elong"][0] >= 20)
    k0 = int(np.argmin(np.abs(days - jd_first)))
    if not vis[k0]:
        idx = np.flatnonzero(vis)
        if len(idx) == 0:
            return 0, float(mags.min()), None, None
        k0 = idx[np.argmin(np.abs(idx - k0))]
    a = k0
    while a > 0 and vis[a - 1]: a -= 1
    b = k0
    while b < len(vis) - 1 and vis[b + 1]: b += 1
    return int(b - a + 1), float(mags.min()), astro.fmt_jd(days[a]), astro.fmt_jd(days[b])


def run_event(ev, cands, log):
    obs = ev["obs"] if ev["kind"] != "none" else evdef.VIS_ONLY.get(ev["id"], [])
    if not obs:
        return []
    jds = [o.jd_ut() for o in obs]
    jd_first, jd_last = min(jds), max(jds)
    s_lo, s_hi = jd_first - 365.25, jd_last + 365.25
    min_ok = ev["min_ok"] if ev["kind"] != "none" else len(obs)
    fits = []
    for c in cands:
        lo, hi = max(c["lo"], s_lo), min(c["hi"], s_hi)
        if lo > hi:
            continue
        step = FINE if c["naked_eye"] == "periodic" else COARSE
        T = np.arange(lo, hi + step / 2, step)
        res = match.scan(c, obs, T_grid=T, min_ok=min_ok)
        per = np.array([p["ok"] for p in res["per_obs"]]).sum(axis=0)
        if step > FINE:
            near = np.flatnonzero(per >= max(1, min_ok - 1))
            centres = list(T[near]) + [res["best_any_T"]]
            fine = np.unique(np.concatenate([np.arange(t - 3, t + 3.01, FINE) for t in centres]))
            fine = fine[(fine >= lo) & (fine <= hi)]
            if len(fine):
                res = match.scan(c, obs, T_grid=fine, min_ok=min_ok)
        n_fine = int(res["mask"].sum())
        if not res["solutions"]:
            continue
        s = res["solutions"][0]
        matched_days = n_fine * FINE
        width = c["hi"] - c["lo"]
        span, mpeak, v0, v1 = vis_span(c, s["T_best"], jd_first, jd_last)
        sols = sorted(res["solutions"], key=lambda x: x["T_start"])
        fits.append(dict(comet=c["name"], n=c["n"], T_best=s["T_best_str"], T_best_jd=s["T_best"],
                         T_range=" | ".join(f"{x['T_start_str'][:10]}..{x['T_end_str'][:10]}" for x in sols[:6])
                         + (f" (+{len(sols)-6} more)" if len(sols) > 6 else ""),
                         n_ok=s["n_ok"], n_tot=len(obs), failed=s["failed"],
                         window_fraction=matched_days / width if width > 0 else float("nan"),
                         matched_days=matched_days, window_days=width,
                         peak_mag=min(o["mag"] for o in s["obs"]), peak_mag_app=mpeak,
                         vis_span=span, vis_from=v0, vis_to=v1, M1=c["M1"], M1_source=c["M1_source"],
                         T_nom=astro.fmt_jd(c["T_nom"]), obs=s["obs"], naked_eye=c["naked_eye"]))
        log(f"   FIT {c['name']} n={c['n']}: T {s['T_best_str']} ok {s['n_ok']}/{len(obs)} "
            f"matched {matched_days:.1f} d of window {width:.0f} d; m_obs {fits[-1]['peak_mag']:.1f}; vis {span} d")
    return fits


def main():
    t0 = time.time()
    logf = open(HERE + "match-1300-1399_runlog.txt", "a")
    def log(s):
        print(s, flush=True); logf.write(s + "\n"); logf.flush()
    only = sys.argv[1:]
    cands = candidates()
    log(f"== run {time.strftime('%Y-%m-%d %H:%M:%S')} candidates {len(cands)}")
    raw = {}
    if os.path.exists(RAW) and only:
        raw = json.load(open(RAW))
    for ev in evdef.events():
        if only and ev["id"] not in only:
            continue
        t1 = time.time()
        log(f"-- {ev['id']} ({ev['kind']}, {len(ev['obs'])} obs, min_ok {ev['min_ok']}) {ev['positions']}")
        fits = run_event(ev, cands, log)
        log(f"   {len(fits)} fits, {time.time()-t1:.0f}s")
        raw[ev["id"]] = dict(ev={k: v for k, v in ev.items() if k != "obs"},
                             obs=[o.label for o in ev["obs"]], fits=fits)
        json.dump(raw, open(RAW, "w"), indent=1, default=float)
    log(f"== done {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
