# diagnostics: per event x named candidate, max number of obs satisfied and best T, with per-obs details
import sys
sys.argv = [sys.argv[0]] + sys.argv[1:]
src = open('/mnt/project-files/comets/matches/code/match-1200-1299_run.py').read().split("if __name__ == '__main__':")[0]
exec(src)
eid, cname = sys.argv[1], sys.argv[2]
kmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
cands = load_candidates()
ev = EVENTS[eid]; obs = ev['obs']
jds = [o.jd_ut() for o in obs]
for cd in cands:
    if cname not in cd['name']:
        continue
    lo = max(cd['lo'], min(jds) - 400); hi = min(cd['hi'], max(jds) + 400)
    if hi <= lo: continue
    res = match.scan(cd['comet'], obs, lo, hi, step=0.5, min_ok=kmin)
    print(cd['name'], cd['n'], 'scan', astro.fmt_jd(lo), astro.fmt_jd(hi), 'nsol', res['n_solutions'])
    oks = np.array([p['ok'] for p in res['per_obs']]); nok = oks.sum(0)
    print('  max n_ok', nok.max(), ' per-obs ok-anywhere:', [int(p['ok'].sum()) for p in res['per_obs']], 'pos_ok', [int(p['pos_ok'].sum()) for p in res['per_obs']])
    k = int(np.argmax(nok - 0.001 * np.array([0]*len(nok)) - 0.0001*np.sum(np.where(oks, np.array([p['sep'] for p in res['per_obs']]), 10), 0)))
    print('  best T', astro.fmt_jd(res['T'][k], True), 'n_ok', nok[k])
    print(match.diagnose(cd['comet'], obs, res['T'][k]))
