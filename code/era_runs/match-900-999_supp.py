"""Supplementary event for match-900-999: insular-005 (AU 917, year only, added to records2 after the 03:05 run).
Writes code/match-900-999_raw_supp.csv and code/match-900-999_runlog_supp.txt. Run: python3 match-900-999_supp.py"""
import importlib.util, csv, time
spec = importlib.util.spec_from_file_location('r9', '/mnt/project-files/comets/matches/code/match-900-999_run.py')
r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
r.EV.clear()
r.ev('E0917', 'insular-005', 'Irish', '0917', '0917', 'none (year only; "sky seen to blaze with a comet")',
     [r.O('917-07-02', date_tol_days=182, date_step=8, lat=53.5, lon=-6.5, label='917 Ireland any')], has_pos=False)
log = []; t0 = time.time(); rows = r.run_event(r.EV[0], log)
cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
with open('/mnt/project-files/comets/matches/code/match-900-999_raw_supp.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
open('/mnt/project-files/comets/matches/code/match-900-999_runlog_supp.txt', 'w').write('E0917 (insular-005) min_ok=1/1\n' + '\n'.join(log) + f'\nTOTAL {time.time()-t0:.0f}s\n')
print(len(rows), time.time() - t0)
