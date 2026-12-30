"""kreutz lead: test the big sungrazer events against Kreutz orientations (N-body angles at the requested return),
geometry-first (mag_limit relaxed to 6 so faint-M1 members like Ikeya-Seki are not rejected on brightness),
then report brightness with each member's own M1.  Observation sets for E1106/E1138 copied from
matches/code/match-1100-1199_run.py.  usage: python3 -I kreutz_lead.py"""
import sys, csv
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
from match import Observation as O, scan, describe
PR = ['/mnt/project-files/comets/orbits/predicted_returns.csv', '/mnt/project-files/comets/orbits/predicted_returns_historic.csv']
def ret(prefix, n):
    for f in PR:
        for r in csv.DictReader(open(f, encoding='utf-8')):
            if r['name'].startswith(prefix) and int(r['n_back']) == n and r['nbody_q']:
                return dict(name=f"{r['name']} n={n}", q=float(r['nbody_q']), e=float(r['e']), i=float(r['nbody_i']), om=float(r['nbody_om']),
                            w=float(r['nbody_w']), M1=float(r['M1']) if r['M1'] else 6.0, tp=0.0, per_y=float(r['per_y']))
KAIFENG = dict(lat=34.8, lon=114.3); HANGZHOU = dict(lat=30.25, lon=120.2); KAESONG = dict(lat=37.97, lon=126.55)
BAGHDAD = dict(lat=33.3, lon=44.4); ENGLAND = dict(lat=51.5, lon=-1.0); ARMENIA = dict(lat=37.2, lon=38.8)
THANGLONG = dict(lat=21.03, lon=105.85); GREECE = dict(lat=38.0, lon=23.7)
def o(date, label, site, **kw):
    kw.setdefault('mag_limit', MAG); return O(date=date, label=label, **site, **kw)
MAG = 6.0
EVENTS = {
 'E1106': (lambda: [o('1105-12-25', 'Baghdad dusk W', BAGHDAD, sky='dusk_west', date_tol_days=15, date_step=3),
    o('1106-02-09', 'Korea dusk SW', KAESONG, sky='dusk_west'),
    o('1106-02-10', 'Song 奎 dusk W', KAIFENG, mansion='奎', sky='dusk_west', ra_slop=8),
    o('1106-02-13', 'Armenia dusk SW', ARMENIA, sky='dusk_west'),
    o('1106-02-16', 'England dusk SW', ENGLAND, sky='dusk_west'),
    o('1106-02-06', 'Dai Viet dusk W', THANGLONG, sky='dusk_west', date_tol_days=5, date_step=1)], 5, '1105-01-01', '1107-01-01'),
 'E1138': (lambda: [o('1138-09-03', 'Song east (dawn)', HANGZHOU, sky='dawn_east'),
    o('1138-09-20', 'still visible', HANGZHOU, mag_limit=5.0)], 2, '1137-06-01', '1139-06-01'),
 'W-372': (lambda: [o('-372-12-20', 'Greece: rose in W at equinoctial sunset, winter (Aristotle/Diodorus)', GREECE, sky='dusk_west', date_tol_days=40, date_step=2),
    o('-371-02-01', 'still visible (many nights)', GREECE, mag_limit=5.0, date_tol_days=20, date_step=2)], 2, '-374-01-01', '-370-12-31'),
}
MEMBERS = [('C/1882 R1-B', 1), ('C/1882 R1-C', 1), ('C/1965 S1-A', 1), ('C/1843 D1', 1)]
MEMBERS_372 = [('C/1882 R1-B', 3), ('C/1843 D1', 3), ('C/1882 R1-C', 3)]
for ev, (mk, mo, lo, hi) in EVENTS.items():
    for nm, n in (MEMBERS_372 if ev == 'W-372' else MEMBERS):
        c = ret(nm, n)
        r = scan(c, mk(), lo, hi, step=0.5, min_ok=mo)
        print(f"== {ev} vs {c['name']} (M1 {c['M1']}, mag_limit {MAG}) frac {r['frac_T_ok']:.5f}")
        print(describe(r, top=2))
