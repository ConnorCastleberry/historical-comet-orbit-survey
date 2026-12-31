"""match-1600-1700: post-process matches/match-1600-1700.csv written by match-1600-1700_run.py (in place; the run's
own output is kept in code/match-1600-1700_scan.csv). Run from orbits/code:
   cd /mnt/project-files/comets/orbits/code && python3 ../../matches/code/match-1600-1700_classify.py
For each fit row: re-evaluate all observations at T_best with the same candidate orientation.
 - drop the fit if no positional observation (mansion/asterism/RA/Dec region) is satisfied (visibility-only),
   or if a satisfied positional observation has max altitude 90-|lat-dec| < 10 deg at the site;
 - NEW-CANDIDATE strength: STRONG only if >= 3 independent positional observations (distinct dates) fit, else WEAK
   (first token of notes). Events left without fits get one UNMATCHED row.
"""
import sys, csv, runpy, shutil
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np
ns = runpy.run_path('/mnt/project-files/comets/matches/code/match-1600-1700_run.py', run_name='lib')
match, astro = ns['match'], ns['astro']
EV = {e['id']: e for e in ns['EV']}
C = ns['candidates']()
OUT = ns['OUTCSV']; SCAN = '/mnt/project-files/comets/matches/code/match-1600-1700_scan.csv'
shutil.copy(OUT, SCAN)
rows = list(csv.DictReader(open(SCAN, encoding='utf-8'))); cols = list(rows[0].keys())
NOALT = {'E1668'}   # record itself says the head was below the horizon (tail-only)
def ispos(o): return bool(o.mansion or o.asterism or o.ra is not None or o.ra_range or o.dec_range)
out, dropped = [], []
for r in rows:
    if r['classification'] in ('UNMATCHED', 'KNOWN-CONTRADICTED'):
        out.append(r); continue
    e = EV[r['event_id']]
    cand = next(c for c in C if c['comet']['name'] == r['comet'] and str(c['n']) == r['return_n'])
    T = astro.parse_date(r['T_best'].lstrip('+'))
    okdates, low = set(), []
    for o in e['obs']:
        if not ispos(o): continue
        ev = match.evaluate_obs_with_date_tol(cand['comet'], o, np.array([T])) if o.date_tol_days else match.evaluate_obs(cand['comet'], o, np.array([T]))
        if not bool(ev['ok'][0]): continue
        dec = float(ev['dec_date'][0])
        if 90 - abs(o.lat - dec) < 10 and r['event_id'] not in NOALT: low.append(f"{o.label} dec {dec:+.0f}")
        okdates.add(o.date)
    if low or not okdates:
        dropped.append(f"{r['event_id']} {r['comet']} n={r['return_n']}: " + ('below 10 deg: ' + '; '.join(low) if low else 'no positional obs satisfied (visibility-only)'))
        continue
    npos = len(okdates)
    sig = (cand['hi'] - cand['lo']) / 6.0
    ksig = (T - cand['Tn']) / sig if sig > 0 else 0.0
    r['notes'] = r['notes'] + f" ; T_best is {ksig:+.1f} sigma from the N-body nominal {astro.fmt_jd(cand['Tn'])}"
    if r['classification'] == 'NEW-CANDIDATE':
        st = 'STRONG' if npos >= 3 else 'WEAK'
        extra = ''
        if e['lit']:
            if st == 'STRONG': st = 'WEAK'; extra = f" Demoted from STRONG ({npos} positions fit): event is confirmed as {e['lit']}; this is an alternative orbit."
            else: extra = f" Event is identified with {e['lit']}; alternative orbit."
            npos = f"{npos}"
        r['notes'] = f"{st} ({npos} independent positional obs fit).{extra} " + r['notes']
    else:
        r['notes'] = f"({npos} independent positional obs fit) " + r['notes']
    out.append(r)
for eid, e in EV.items():
    if not any(o['event_id'] == eid for o in out):
        base = next(x for x in rows if x['event_id'] == eid)
        u = {k: base[k] for k in cols}
        u.update(comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', window_fraction='', peak_mag='',
                 classification='UNMATCHED', literature_ref='', notes=(e['note'] + ' ; ' if e['note'] else '') + 'fits rejected (visibility-only or below 10 deg altitude)')
        out.append(u)
order = {k: i for i, k in enumerate(EV)}
for x in out:
    if x['classification'] == 'NEW-CANDIDATE':
        others = sorted({y['comet'] for y in out if y['event_id'] == x['event_id'] and y['comet'] != x['comet'] and y['classification'] in ('NEW-CANDIDATE', 'KNOWN-CONFIRMED')})
        if others: x['notes'] = x['notes'].replace(').', f'); AMBIGUOUS: {len(others)} other orbit(s) also fit ({", ".join(o.split(" (")[0] for o in others)}).', 1)
out.sort(key=lambda x: (order[x['event_id']], x['classification'] != 'KNOWN-CONFIRMED', x['comet'], x['return_n']))
with open(OUT, 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
import collections
print(len(out), 'rows;', len(dropped), 'dropped'); print('\n'.join(dropped))
print(collections.Counter(x['classification'] + ('/' + x['notes'].split(' ')[0] if x['classification'] == 'NEW-CANDIDATE' else '') for x in out))
