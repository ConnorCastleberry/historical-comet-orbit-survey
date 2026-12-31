"""Supplementary events for match-1000-1099 (records added after the 03:05 run): vietnam-012/013 (1098), deep-goryeo-009 (1032-10).
Run: python3 match-1000-1099_supp.py  (needs /tmp/m10/periodic.json = copy of code/match-1000-1099_periodic.json)
Writes code/match-1000-1099_fits_supp.json and appends to code/match-1000-1099_details.txt"""
import sys, json, importlib.util, time, os, shutil
os.makedirs('/tmp/m10', exist_ok=True)
if not os.path.exists('/tmp/m10/periodic.json'):
    shutil.copy('/mnt/project-files/comets/matches/code/match-1000-1099_periodic.json', '/tmp/m10/periodic.json')
spec = importlib.util.spec_from_file_location('r10', '/mnt/project-files/comets/matches/code/match-1000-1099_run.py')
r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
import astro
r.EVENTS.clear()
HANOI = dict(lat=21.0, lon=105.8)
r.ev('E1000-46', 'vietnam-012;vietnam-013', '1098-08-29', '1098-09-27', 'Vietnamese', 'no position (lunar 8th month)',
     [r.O('1098-09-12', HANOI, date_tol_days=14, label='1098 8th month hui')], kind='vis')
r.ev('E1000-47', 'deep-goryeo-009', '1032-10-01', '1032-10-30', 'Korean', 'no position ("like a comet", 10th month)',
     [r.O('1032-10-15', r.KAESONG, date_tol_days=14, label='1032-10 如彗')], kind='vis')
rets = r.load_returns(); out = []
with open('/mnt/project-files/comets/matches/code/match-1000-1099_details.txt', 'a', encoding='utf-8') as fh:
    for e in r.EVENTS:
        t1 = time.time()
        fh.write(f"\n\n================ {e['id']} {e['d0']}..{e['d1']} [{e['recs']}] {e['positions']} (supplementary run)\n")
        rr = r.run_event(e, rets, fh)
        print(e['id'], len(rr), 'fits', f"{time.time()-t1:.0f}s", flush=True)
        out.append((e['id'], [dict(name=x['ret']['name'], n=x['ret']['n'], T=x['best']['T_best_str'], Trange=x['Trange'],
                    n_ok=x['best']['n_ok'], nobs=len(e['obs']), failed=x['best']['failed'], ok_days=x['ok_days'],
                    ok_days_mag=x['ok_days_mag'], frac=x['frac'], peak=x['peak'], brightest=x['brightest'],
                    T_bright=astro.fmt_jd(x['T_bright'], True), endmag=x['endmag'], endel=x['endel'],
                    win_lo=astro.fmt_jd(x['ret']['lo']), win_hi=astro.fmt_jd(x['ret']['hi']), n_sol=x['n_sol'],
                    M1src=x['ret']['M1src']) for x in rr]))
json.dump(out, open('/mnt/project-files/comets/matches/code/match-1000-1099_fits_supp.json', 'w'), ensure_ascii=False, indent=1)
