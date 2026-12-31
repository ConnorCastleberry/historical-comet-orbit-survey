"""Supplementary scan (resume run, 2026-12-15): the same EVENTS as match-pre-100bc_run.py against
orbits/predicted_returns_historic.csv (written by the orbits-historic agent after the first run).
Skips returns with naked_eye 'unlikely' or 'n/a' and those without T_nbody.
Run: python3 -I match-pre-100bc_historic.py [ERA_MAX_YEAR] [module]   -> code/match-pre-100bc_historic_raw.json
"""
import sys, os, csv, json, time, importlib.util
CODE = '/mnt/project-files/comets/matches/code/'
modname = sys.argv[2] if len(sys.argv) > 2 else 'match-pre-100bc_run'
spec = importlib.util.spec_from_file_location('runmod', CODE + modname + '.py')
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
from match import load_comet
ORB = '/mnt/project-files/comets/orbits/'
ERA_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else -95
ERA_MIN = -1100
def yr(s):
    s = s.strip(); return (-1 if s.startswith('-') else 1) * int(s.lstrip('+-').split('-')[0])
cands = []
for r in csv.DictReader(open(ORB + 'predicted_returns_historic.csv', encoding='utf-8')):
    if r['naked_eye'].startswith(('unlikely', 'n/a')) or not r['T_nbody'][:1] in '+-':
        continue
    try:
        lo, hi = R.J(r['win_3sig_lo']), R.J(r['win_3sig_hi'])
    except Exception:
        continue
    if yr(r['win_3sig_lo']) > ERA_MAX or yr(r['win_3sig_hi']) < ERA_MIN:
        continue
    base = load_comet(r['name'], path=ORB + 'elements_historic.csv')
    c = dict(base)
    if r['nbody_q'] and r['nbody_P_osc_y']:
        q = float(r['nbody_q']); P = float(r['nbody_P_osc_y']); a = P ** (2 / 3)
        c.update(q=q, e=(1 - q / a if a > q else base['e']), i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
    c['M1'] = float(r['M1']) if r['M1'] else 6.0
    cands.append(dict(comet=c, name=r['name'] + ' [historic]', n=int(r['n_back']), lo=lo, hi=hi, Tn=r['T_nbody'],
                      naked=r['naked_eye'], orient='N-body osculating (predicted_returns_historic)', kind='LPC-historic'))
print('historic candidates', len(cands), [c['name'] + '#' + str(c['n']) for c in cands], flush=True)
out = {}
t0 = time.time()
for ev in R.EVENTS:
    t1 = time.time()
    out[ev['id']] = R.run_event(ev, cands, verbose=True)
    print(f"## {ev['id']} fits={len(out[ev['id']])} {time.time()-t1:.0f}s", flush=True)
json.dump(out, open(CODE + modname.replace('_run', '') + '_historic_raw.json', 'w'), ensure_ascii=False, indent=1)
print('total', round(time.time() - t0), 's')
