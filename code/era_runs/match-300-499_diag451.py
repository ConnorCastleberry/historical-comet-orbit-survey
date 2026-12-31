"""Diagnose Halley 451 (E49) calibration: per-observation check across T near 451-06-28."""
import sys, importlib.util, numpy as np
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import match, astro
D = '/mnt/project-files/comets/matches/'
spec = importlib.util.spec_from_file_location('r300', D + 'code/match-300-499_run.py')
r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
cands = [c for c in r.load_candidates() if c['name'] == '1P/Halley' and abs(c['Tn'] - astro.parse_date('451-06-28')) < 600]
ev = next(e for e in r.EVENTS if e['id'] == 'E49')
for cd in cands:
    print('N-body T', astro.fmt_jd(cd['Tn']))
    T = np.arange(astro.parse_date('451-05-01'), astro.parse_date('451-09-01'), 1.0)
    per, nok, tot, comb = r.run_scan(cd['comet'], ev['obs'], T, 5)
    k = int(np.argmax(nok * 1000 - tot))
    print('max n_ok', nok.max(), 'at', astro.fmt_jd(T[k]))
    for alts, p in zip(ev['obs'], per):
        print(f"  {alts[0].label:40s} ok_any={int(p['ok'].sum())}  at best: ok={bool(p['ok'][k])} RA {p['ra_date'][k]:.1f} Dec {p['dec_date'][k]:+.1f} m {p['mag'][k]:.1f} el {p['elong'][k]:.0f}")
    Tl = astro.parse_date('451-06-28')
    print(match.diagnose(cd['comet'], [a[0] for a in ev['obs']], Tl))
