"""Monte Carlo false-alarm calibration of the grading rules (placebo test).

Run from the repository root:  python3 code/placebo_null.py [--n1 1000] [--n2 16] [--procs 4] [--slop 3]
                               [--cands all|modern] [--tag _x]

Candidate population (--cands): "all" (default) = every non-periodic comet of the
orbit library whose N-body 3-sigma window overlaps the event dates within a year,
i.e. the 218 SBDB comets (data/predicted_returns.csv) AND the 39 historic and
literature orbits (data/predicted_returns_historic.csv), as in the era runs;
"modern" = data/predicted_returns.csv only (the population of the first version
of this script, kept as a sensitivity case).

All events are encoded uniformly from the catalogue (uniform_obs.py).  For every
event with >= 3 positional observations (the minimum for PLAUSIBLE) the scan is
run against the same candidate comets, windows and tolerances as the real event,
and the strict criteria are applied:
  PLAUSIBLE-level : some comet satisfies >= 3 positional observations (min_ok rule);
  STRONG-level    : the same with window fraction <= 1e-3;
  STRONG-rule     : STRONG-level, all observations satisfied and no other comet fitting fully.
(The altitude and literature conditions of STRONG are not part of the test.)

Three null hypotheses:
  N1 position-randomised: every recorded mansion/asterism is replaced by one drawn
     at random from the catalogue's own list of recorded positions (empirical
     frequencies); dates, sky conditions, tolerances and the comet list are kept.
  N3 track-rotated: the whole recorded track (every mansion/asterism of the event)
     is rotated by one random angle of 30-330 deg in right ascension; dates,
     declinations, relative motion, sky conditions and comets are kept.
  N2 date-shifted: all dates of the event are shifted by the same random whole
     number of years k, 5 <= |k| <= 50 (season and the real, coherent track kept);
     the candidate comets are re-selected for the shifted dates.  Because T is
     scanned freely and the Earth's position repeats after whole years, a comet
     whose window covers both dates fits the shifted event exactly as it fits the
     real one; N2 therefore measures the year-degeneracy of a fit, not a chance rate.
  N5 Sun-relative: all dates of the event are shifted by one random number of days
     d, 30 <= d <= 330, and the whole recorded track is rotated in right ascension by
     the change of the Sun's right ascension over d days.  The track keeps its place
     and motion relative to the Sun (elongation, dawn/dusk side, sky conditions), but
     the link to any particular orbit is broken.  The comet list is kept.  Trials with
     90 <= d <= 270 are also summarised separately (N5b).
Non-stellar-free sample: the supernovae of 1181 and 1604 and the guest star of 1592
(E0462, E0637, E0633) are not comets and are excluded (--keep-noncomets keeps them).
Single-observation events are also scanned (real positions) to give the
single-position pass fraction used in the binomial estimate.

Outputs: data/derived/placebo_events.csv (per event), data/derived/placebo_summary.csv,
         data/derived/placebo_summary.txt
"""
import argparse
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uniform_obs as U  # noqa: E402

OUT = os.path.join(U.ROOT, "data", "derived")
STEP = 2.0
YEAR = 365.25

G = {}
NONCOMETS = {"E0462", "E0633", "E0637"}   # SN 1181, guest star 1592 (nova candidate), SN 1604


HISTORIC = os.path.join(U.DATA, "predicted_returns_historic.csv")


def _init(slop=U.SLOP, cands="all", n5=0):
    G["slop"] = slop
    G["n5"] = n5
    G["R"] = U.load_records()
    G["E"] = U.event_observations(G["R"])
    G["C"] = U.load_candidates() + (U.load_candidates(HISTORIC) if cands == "all" else [])
    G["pool"] = U.all_positions_pool(G["R"])


def _pairs_geo(obs, cands):
    out = []
    for cd in cands:
        T = U.t_grid(cd, obs[0]["jd"], obs[-1]["jd"], STEP)
        if len(T) == 0:
            continue
        out.append((cd, U.precompute(cd["c"], obs, T), cd["hi"] - cd["lo"]))
    return out


def _grade(pairs, positions, dra=0.0):
    res = []
    for cd, geo, wdays in pairs:
        oks = np.array([U.obs_ok(g, p, slop=G.get("slop", U.SLOP), dra=dra) for g, p in zip(geo, positions)])
        res.append(U.grade_pair(oks, STEP, wdays))
    return U.grade_event(res), res


def work_event(args):
    eid, n1, n2, seed = args
    rng = np.random.default_rng(seed)
    obs = G["E"][eid]
    n = len(obs)
    cands = U.select_candidates(G["C"], obs[0]["jd"], obs[-1]["jd"])
    pairs = _pairs_geo(obs, cands)
    real, real_pairs = _grade(pairs, [o["pos"] for o in obs])
    row = dict(event=eid, n_obs=n, n_cand=len(pairs), year=round((obs[0]["jd"] - 1721057.5) / YEAR, 1),
               real_nfit=real["n_fit"], real_nfull=real["n_full"], real_plaus=int(real["plaus"]),
               real_strong=int(real["strong"]), real_strong_rule=int(real["strong_rule"]),
               real_comets=";".join(cd["c"]["name"].split(" (")[0] for (cd, _, _), p in zip(pairs, real_pairs)
                                    if p is not None and p["n_ok"] >= 3))
    if n < 3:
        return row
    pool = G["pool"]
    n5 = G.get("n5", 0)
    if n5:
        mid = 0.5 * (obs[0]["jd"] + obs[-1]["jd"])
        s0 = _sun_ra(mid)
        k5 = dict(plaus=0, strong=0, strong_rule=0, nfit=0, n=0)
        k5b = dict(plaus=0, strong=0, strong_rule=0, nfit=0, n=0)
        for _ in range(n5):
            dd = int(rng.integers(30, 331))
            dra = (_sun_ra(mid + dd) - s0) % 360.0
            sobs = [dict(o, jd=o["jd"] + dd) for o in obs]
            g, _ = _grade(_pairs_geo(sobs, cands), [o["pos"] for o in obs], dra=dra)
            for kk in ([k5, k5b] if 90 <= dd <= 270 else [k5]):
                kk["plaus"] += g["plaus"]; kk["strong"] += g["strong"]; kk["strong_rule"] += g["strong_rule"]
                kk["nfit"] += g["n_fit"]; kk["n"] += 1
        for nm, kk in (("n5", k5), ("n5b", k5b)):
            row.update({nm: kk["n"], f"{nm}_plaus": kk["plaus"], f"{nm}_strong": kk["strong"],
                        f"{nm}_strong_rule": kk["strong_rule"], f"{nm}_mean_nfit": kk["nfit"] / max(kk["n"], 1)})
    k1 = dict(plaus=0, strong=0, strong_rule=0, nfit=0)
    for _ in range(n1):
        pos = [pool[i] for i in rng.integers(0, len(pool), n)]
        g, _ = _grade(pairs, pos)
        k1["plaus"] += g["plaus"]; k1["strong"] += g["strong"]; k1["strong_rule"] += g["strong_rule"]
        k1["nfit"] += g["n_fit"]
    row.update(n1=n1, n1_plaus=k1["plaus"], n1_strong=k1["strong"], n1_strong_rule=k1["strong_rule"],
               n1_mean_nfit=k1["nfit"] / max(n1, 1))
    k3 = dict(plaus=0, strong=0, strong_rule=0, nfit=0)
    for _ in range(n1):
        g, _ = _grade(pairs, [o["pos"] for o in obs], dra=float(rng.uniform(30.0, 330.0)))
        k3["plaus"] += g["plaus"]; k3["strong"] += g["strong"]; k3["strong_rule"] += g["strong_rule"]
        k3["nfit"] += g["n_fit"]
    row.update(n3=n1, n3_plaus=k3["plaus"], n3_strong=k3["strong"], n3_strong_rule=k3["strong_rule"],
               n3_mean_nfit=k3["nfit"] / max(n1, 1))
    k2 = dict(plaus=0, strong=0, strong_rule=0, nfit=0)
    for _ in range(n2):
        k = int(rng.integers(5, 51)) * (1 if rng.random() < 0.5 else -1)
        dj = round(k * YEAR)
        sobs = [dict(o, jd=o["jd"] + dj) for o in obs]
        sc = U.select_candidates(G["C"], sobs[0]["jd"], sobs[-1]["jd"])
        g, _ = _grade(_pairs_geo(sobs, sc), [o["pos"] for o in sobs])
        k2["plaus"] += g["plaus"]; k2["strong"] += g["strong"]; k2["strong_rule"] += g["strong_rule"]
        k2["nfit"] += g["n_fit"]
    row.update(n2=n2, n2_plaus=k2["plaus"], n2_strong=k2["strong"], n2_strong_rule=k2["strong_rule"],
               n2_mean_nfit=k2["nfit"] / max(n2, 1))
    return row


def _sun_ra(jd):
    import astro
    g = astro.comet_geometry(1.0, 0.99, 10.0, 10.0, 10.0, np.array([jd]), float(astro.ut_to_tt(jd)))
    return float(np.ravel(g["sun_ra_date"])[0])


def wilson(k, n, z=1.0):
    if n == 0:
        return (float("nan"),) * 3
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n1", type=int, default=1000)
    ap.add_argument("--n2", type=int, default=16)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument("--slop", type=float, default=U.SLOP, help="position tolerance added to mansions/asterisms (deg)")
    ap.add_argument("--cands", default="all", choices=("all", "modern"),
                    help="candidate orbits: all = SBDB + historic library (default); modern = SBDB only")
    ap.add_argument("--tag", default="", help="suffix for the output file names")
    ap.add_argument("--n5", type=int, default=0, help="Sun-relative (N5) trials per event (0 = not run)")
    ap.add_argument("--keep-noncomets", action="store_true", help="keep SN 1181, SN 1604 and the 1592 guest star")
    ap.add_argument("--limit", type=int, default=0, help="test mode: first N multi-observation events only")
    a = ap.parse_args()
    _init(a.slop, a.cands, a.n5)
    E = G["E"] if a.keep_noncomets else {e: v for e, v in G["E"].items() if e not in NONCOMETS}
    multi = sorted(e for e, v in E.items() if len(v) >= 3)
    single = sorted(e for e, v in E.items() if len(v) == 1)
    if a.limit:
        multi, single = multi[:a.limit], single[:a.limit]
    jobs = [(e, a.n1, a.n2, a.seed + k) for k, e in enumerate(multi)] + [(e, 0, 0, 0) for e in single]
    t0 = time.time()
    with Pool(a.procs, initializer=_init, initargs=(a.slop, a.cands, a.n5)) as p:
        rows = []
        for k, r in enumerate(p.imap_unordered(work_event, jobs, chunksize=1)):
            rows.append(r)
            if k % 20 == 0:
                print(f"{k + 1}/{len(jobs)} events, {time.time() - t0:.0f} s", flush=True)
    rt = time.time() - t0
    rows.sort(key=lambda r: r["event"])
    cols = ["event", "year", "n_obs", "n_cand", "real_nfit", "real_nfull", "real_plaus", "real_strong",
            "real_strong_rule", "real_comets", "n1", "n1_plaus", "n1_strong", "n1_strong_rule", "n1_mean_nfit",
            "n3", "n3_plaus", "n3_strong", "n3_strong_rule", "n3_mean_nfit",
            "n2", "n2_plaus", "n2_strong", "n2_strong_rule", "n2_mean_nfit"]
    nulls = ("n1", "n3", "n2")
    if a.n5:
        nulls += ("n5", "n5b")
        cols += [f"{nn}{x}" for nn in ("n5", "n5b") for x in ("", "_plaus", "_strong", "_strong_rule", "_mean_nfit")]
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, f"placebo_events{a.tag}.csv"), "w", encoding="utf-8") as f:
        f.write(",".join(cols) + "\n")
        for r in rows:
            f.write(",".join(str(round(r[c], 4) if isinstance(r.get(c), float) else r.get(c, "")) for c in cols) + "\n")

    M = [r for r in rows if r["n_obs"] >= 3]
    S = [r for r in rows if r["n_obs"] == 1]
    lines = [f"placebo_null.py: {len(M)} events with >=3 positional observations, {len(S)} single-observation events; "
             f"position tolerance {a.slop} deg; candidate orbits: {a.cands}; N1 = N3 = {a.n1} position-randomised/track-rotated trials and N2 = {a.n2} date-shifted trials per event; N5 = {a.n5} Sun-relative trials per event; non-comets {'kept' if a.keep_noncomets else 'excluded'}; run time {rt:.0f} s.",
             "Per-event chance rate (Wilson 1-sigma interval), pooled over events in each class:"]
    summ = []
    for lab, sel in (("3", lambda r: r["n_obs"] == 3), ("4-5", lambda r: 4 <= r["n_obs"] <= 5),
                     ("6-10", lambda r: r["n_obs"] >= 6), ("all >=3", lambda r: True)):
        g = [r for r in M if sel(r)]
        if not g:
            continue
        out = dict(n_obs=lab, events=len(g), real_plaus=sum(r["real_plaus"] for r in g),
                   real_strong=sum(r["real_strong"] for r in g), real_strong_rule=sum(r["real_strong_rule"] for r in g))
        for nn in nulls:
            tot = sum(r[nn] for r in g)
            for crit in ("plaus", "strong", "strong_rule"):
                k = sum(r[f"{nn}_{crit}"] for r in g)
                p, lo, hi = wilson(k, tot)
                out[f"{nn}_{crit}"] = p; out[f"{nn}_{crit}_lo"] = lo; out[f"{nn}_{crit}_hi"] = hi
                # expected number of chance events = sum over events of per-event rate
                out[f"{nn}_{crit}_expected"] = sum(r[f"{nn}_{crit}"] / r[nn] for r in g if r[nn])
        summ.append(out)
        lines.append(f"  n_obs {lab:7s} events {len(g):3d} | real: PLAUS-level {out['real_plaus']}, STRONG-level "
                     f"{out['real_strong']}, STRONG-rule {out['real_strong_rule']}")
        for nn, nm in (("n1", "N1 random positions"), ("n3", "N3 track rotated  "), ("n2", "N2 date-shifted  "),
                       ("n5", "N5 Sun-relative 30-330 d"), ("n5b", "N5b Sun-relative 90-270 d"))[:len(nulls)]:
            lines.append(f"      {nm}: P(PLAUS) {out[nn + '_plaus']:.3f} [{out[nn + '_plaus_lo']:.3f},{out[nn + '_plaus_hi']:.3f}]"
                         f"  P(STRONG-level) {out[nn + '_strong']:.4f} [{out[nn + '_strong_lo']:.4f},{out[nn + '_strong_hi']:.4f}]"
                         f"  P(STRONG-rule) {out[nn + '_strong_rule']:.4f} [{out[nn + '_strong_rule_lo']:.4f},{out[nn + '_strong_rule_hi']:.4f}]"
                         f"  expected chance events: PLAUS {out[nn + '_plaus_expected']:.1f}, STRONG-level "
                         f"{out[nn + '_strong_expected']:.2f}, STRONG-rule {out[nn + '_strong_rule_expected']:.2f}")
    # binomial estimate from the single-position multiplicity
    f1 = [r["real_nfit"] / r["n_cand"] for r in S if r["n_cand"]]
    fbar = float(np.mean(f1)) if f1 else float("nan")
    lines.append(f"Single-observation events: mean {np.mean([r['real_nfit'] for r in S]):.1f} of "
                 f"{np.mean([r['n_cand'] for r in S]):.1f} candidate comets fit (median {np.median([r['real_nfit'] for r in S]):.0f}); "
                 f"pass fraction f1 = {fbar:.3f}.")
    exp_b = 0.0
    for r in M:
        n, m = r["n_obs"], U.min_ok_for(r["n_obs"])
        need = max(3, m)
        ptail = sum(math.comb(n, j) * fbar ** j * (1 - fbar) ** (n - j) for j in range(need, n + 1))
        lam = r["n_cand"] * ptail
        r["binom_p"] = 1 - math.exp(-lam)
        exp_b += r["binom_p"]
    lines.append(f"Binomial/Poisson estimate (independent observations, per-comet pass probability f1, >= max(3, min_ok) "
                 f"satisfied, Poisson over candidates): expected chance PLAUSIBLE-level events among the {len(M)} = {exp_b:.1f}")
    for lab, lo_, hi_ in (("3", 3, 3), ("4-5", 4, 5), ("6-10", 6, 99)):
        g = [r["binom_p"] for r in M if lo_ <= r["n_obs"] <= hi_]
        if g:
            lines.append(f"    n_obs {lab}: mean binomial P(chance PLAUS) = {np.mean(g):.3f}")
    with open(os.path.join(OUT, f"placebo_summary{a.tag}.csv"), "w") as f:
        keys = list(summ[0].keys())
        f.write(",".join(keys) + "\n")
        for s in summ:
            f.write(",".join(f"{s[k]:.5g}" if isinstance(s[k], float) else str(s[k]) for k in keys) + "\n")
    txt = "\n".join(lines)
    open(os.path.join(OUT, f"placebo_summary{a.tag}.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
