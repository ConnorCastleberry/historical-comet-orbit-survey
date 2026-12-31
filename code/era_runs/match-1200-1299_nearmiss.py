# near-miss table: for each event, candidates ranked by the max number of observations satisfied at any T
import sys
src = open('/mnt/project-files/comets/matches/code/match-1200-1299_run.py').read().split("if __name__ == '__main__':")[0]
exec(src)
cands = load_candidates()
for eid in sys.argv[1:]:
    obs = EVENTS[eid]['obs']; jds = [o.jd_ut() for o in obs]
    rows = []
    seen = set()
    for cd in cands:
        lo = max(cd['lo'], min(jds) - 400); hi = min(cd['hi'], max(jds) + 400)
        if hi <= lo or (cd['name'], round(cd['comet']['om'])) in seen: continue
        seen.add((cd['name'], round(cd['comet']['om'])))
        res = match.scan(cd['comet'], obs, lo, hi, step=1.0, min_ok=1)
        oks = np.array([p['ok'] for p in res['per_obs']]); nok = oks.sum(0)
        pos = np.array([p['pos_ok'] & p['elong_ok'] & p['sky_ok'] for p in res['per_obs']]).sum(0)
        k = int(np.argmax(nok * 100 + pos)); kp = int(np.argmax(pos * 100 + nok))
        rows.append((nok[k], pos.max(), cd['name'], cd['n'], astro.fmt_jd(res['T'][k])[:11], astro.fmt_jd(res['T'][kp])[:11],
                     [o.label[:14] for o, p in zip(obs, res['per_obs']) if not p['ok'][k]]))
    rows.sort(key=lambda r: (-r[0], -r[1]))
    print(f'== {eid} ({len(obs)} obs, min_ok {EVENTS[eid].get("min_ok", len(obs))})')
    for r in rows[:8]:
        print('  ', r)
