"""Test literature link E500-45 (676) = C/1743 X1 n=3 (Meyer & Kronk 2025) with orbits/predicted_returns_historic.csv
(N-body orientation for that return). Same observations as match-500-699_scan.py E500-45."""
import sys, csv
SRC = open('/mnt/project-files/comets/matches/code/match-500-699_scan.py', encoding='utf-8').read()
head = SRC.split('# ---------------------------------------------------------------- candidates')[0]
g = {}; exec(compile(head, 'scan[head]', 'exec'), g)
match, np, astro = g['match'], g['np'], g['astro']
ev = [e for e in g['E'] if e['id'] == 'E500-45'][0]
r = [x for x in csv.DictReader(open('/mnt/project-files/comets/orbits/predicted_returns_historic.csv')) if x['name'].startswith('C/1743 X1') and x['n_back'] == '3'][0]
q = float(r['nbody_q']); P = float(r['nbody_P_osc_y']); a = P ** (2/3)
for M1 in (6.0, 4.0, 2.0, 0.5):
    c = dict(name=r['name'], q=q, e=1 - q/a, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']), tp=float(r['T_nbody_jd']), M1=M1)
    for mok in (4, 3):
        res = match.scan(c, ev['obs'], '0675-08-01', '0677-08-01', step=1.0, min_ok=mok)
        print(f'M1={M1} min_ok={mok}:', match.describe(res)[:1500])
c = dict(name=r['name'], q=q, e=1 - q/a, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']), tp=float(r['T_nbody_jd']), M1=4.0)
print(match.diagnose(c, ev['obs'], '0676-11-04'))
