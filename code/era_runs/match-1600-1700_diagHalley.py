"""match-1600-1700: why did 1P/Halley 1607 and 1682 not fit? diagnose each observation at the literature T."""
import sys, json, runpy
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
ns = runpy.run_path('/mnt/project-files/comets/matches/code/match-1600-1700_run.py', run_name='lib')
import match
nb = json.load(open(ns['NBJSON']))
EV = {e['id']: e for e in ns['EV']}
for key, eid, T in [('1P/Halley|1607-10-27', 'E1607', '1607-10-27.5'), ('1P/Halley|1682-09-15', 'E1682', '1682-09-15.3')]:
    d = nb[key]; c = match.load_comet(d['name']); c.update(q=d['q'], e=d['e'], i=d['i'], om=d['om'], w=d['w'])
    print('==', key, eid, 'T', T)
    print(match.diagnose(c, EV[eid]['obs'], T))
