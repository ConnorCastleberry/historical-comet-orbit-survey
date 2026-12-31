"""Resume wrapper for match-100bc-99 (2026-12-15, after usage-limit cut-off; the original run never wrote output).
Runs match-100bc-99_run.py unchanged except:
  * record ids from records2/byzantine.csv attached (byzantine-001 -> E30, -002 -> E12, -004 -> E22) and
    byzantine-003 (AD 14, Dio omen list, no position) added as no-scan event E40;
  * candidate returns from orbits/predicted_returns_historic.csv (orbits-historic agent) added, skipping
    naked_eye 'unlikely'/'n/a' and rows without T_nbody; names suffixed ' [historic]'.
Run: python3 -I match-100bc-99_resume.py   (same CLI as the run script: --only, --out)
"""
import sys, csv, importlib.util
CODE = '/mnt/project-files/comets/matches/code/'
spec = importlib.util.spec_from_file_location('m100', CODE + 'match-100bc-99_run.py')
M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
from match import load_comet
ORB = '/mnt/project-files/comets/orbits/'
ADD = {'E30': ';byzantine-001', 'E12': ';byzantine-002', 'E22': ';byzantine-004'}
_events = M.events
def events():
    E = _events()
    for e in E:
        if e['id'] in ADD:
            e['recs'] += ADD[e['id']]; e['cultures'] += ';Byzantine (Zonaras, derivative)'
    return E
M.events = events
M.NOSCAN.append(("E40", "byzantine-003", "Byzantine (Zonaras after Dio 56.29)", "14", "14",
                 "year-only omen list ('comet stars, blood-coloured' before Augustus' death); no position; not scanned"))
_load = M.load_returns
def yr(s):
    s = s.strip(); return (-1 if s.startswith('-') else 1) * int(s.lstrip('+-').split('-')[0])
def load_returns():
    out = _load()
    nh = 0
    for r in csv.DictReader(open(ORB + 'predicted_returns_historic.csv', encoding='utf-8')):
        if r['naked_eye'].startswith(('unlikely', 'n/a')) or not r['T_nbody'][:1] in '+-':
            continue
        try:
            lo, hi = M.jd(r['win_3sig_lo']), M.jd(r['win_3sig_hi'])
        except Exception:
            continue
        if yr(r['win_3sig_lo']) > 100 or yr(r['win_3sig_hi']) < -100:
            continue
        base = load_comet(r['name'], path=ORB + 'elements_historic.csv')
        el = dict(name=r['name'] + ' [historic]', M1=float(r['M1'] or 6), tp=None)
        try:
            q = float(r['nbody_q']); P = float(r['nbody_P_osc_y']); a = P ** (2 / 3)
            el.update(q=q, e=1 - q / a, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']), orient='nbody(historic)')
        except Exception:
            el.update(q=base['q'], e=base['e'], i=base['i'], om=base['om'], w=base['w'], orient='modern(historic)')
        out.append(dict(comet=el, n=int(r['n_back']), lo=lo, hi=hi, T_nb=r['T_nbody'], naked=r['naked_eye'])); nh += 1
    print('returns', len(out), 'of which historic', nh, flush=True)
    return out
M.load_returns = load_returns
if __name__ == '__main__':
    M.main()
