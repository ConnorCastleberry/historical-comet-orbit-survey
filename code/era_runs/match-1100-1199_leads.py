"""Near-miss check of the RESUME_TASKS lead targets for match-300-499, match-1100-1199, match-1200-1299.
For each lead comet/return: every event of the slug whose dates fall within the 3-sigma window (+-1 yr) is scanned
with min_ok=1 (T step 2 d over the overlap of window and event+-400 d); reports max #obs satisfied, the observations
satisfied at that T, and the T. Output: code/match-1100-1199_leads.txt (also covers the 300-499 and 1200-1299 leads).
Run: cd /mnt/project-files/comets/orbits/code && python3 /mnt/project-files/comets/matches/code/match-1100-1199_leads.py"""
import sys, csv, importlib.util, numpy as np
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import match, astro
D = '/mnt/project-files/comets/matches/code/'
ORB = '/mnt/project-files/comets/orbits/'

def events_300():
    spec = importlib.util.spec_from_file_location('r300', D + 'match-300-499_run.py')
    r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
    return {e['id']: [a[0] for a in e['obs']] for e in r.EVENTS if e['obs']}

def events_1100():
    g = {}
    exec(open(D + 'match-1100-1199_run.py').read().split('# ---- candidates')[0], g)
    return {e['id']: e['obs'] for e in g['EV'] if e['obs']}

def events_1200():
    g = {}
    exec(open(D + 'match-1200-1299_run.py').read().split("if __name__ == '__main__':")[0], g)
    return {k: v['obs'] for k, v in g['EVENTS'].items()}

PR = list(csv.DictReader(open(ORB + 'predicted_returns.csv', encoding='utf-8')))
def cand(name, n):
    r = next(x for x in PR if name in x['name'] and int(x['n_back']) == n)
    c = match.load_comet(r['name'])
    q = float(r['nbody_q']); P = float(r['nbody_P_osc_y']); a = P ** (2 / 3)
    c.update(q=q, e=1 - q / a, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
    return r, c, astro.parse_date(r['win_3sig_lo']), astro.parse_date(r['win_3sig_hi'])

LEADS = [('300-499', events_300, 'C/1969 Y1', 1),
         ('1100-1199', events_1100, 'C/1882 R1-B', 1), ('1100-1199', events_1100, 'C/1965 S1-A', 1),
         ('1100-1199', events_1100, 'C/1861 J1', 2), ('1100-1199', events_1100, 'C/1983 H1', 1),
         ('1100-1199', events_1100, 'C/1963 A1', 1),
         ('1200-1299', events_1200, 'C/1882 R1-A', 1), ('1200-1299', events_1200, '153P', 2)]
out = []
cache = {}
for era, fn, name, n in LEADS:
    evs = cache.setdefault(era, fn())
    try:
        r, c, lo, hi = cand(name, n)
    except StopIteration:
        out.append(f'## {era} {name} n={n}: not in predicted_returns.csv'); continue
    out.append(f"## {era} lead {r['name']} n={n}: T_nbody {r['T_nbody'][:12]} 3sig {r['win_3sig_lo']}..{r['win_3sig_hi']} ({r['naked_eye']})")
    res_rows = []
    for eid, obs in evs.items():
        jds = [o.jd_ut() for o in obs]
        a, b = max(lo, min(jds) - 400), min(hi, max(jds) + 400)
        if b <= a:
            continue
        res = match.scan(c, obs, a, b, step=2.0, min_ok=1)
        oks = np.array([p['ok'] for p in res['per_obs']]); nok = oks.sum(0)
        k = int(np.argmax(nok))
        res_rows.append((int(nok[k]), len(obs), eid, astro.fmt_jd(res['T'][k])[:12],
                         [o.label for o, p in zip(obs, res['per_obs']) if p['ok'][k]]))
    res_rows.sort(key=lambda x: (-x[0] / x[1], -x[0]))
    for x in res_rows[:6]:
        out.append(f"   {x[2]}: max {x[0]}/{x[1]} obs at T {x[3]}; ok: {'; '.join(x[4])}")
    print('\n'.join(out[-7:]), flush=True)
open(D + 'match-1100-1199_leads.txt', 'w').write('\n'.join(out) + '\n')
