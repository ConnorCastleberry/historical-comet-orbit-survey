"""Post-process ../match-700-899.csv written by match-700-899_run2.py (run once, idempotent via _raw copy):
 - fix classification bug in run.py: lit year '877' has len 3, so the year-only branch (len==4) never fired ->
   153P E877 row wrongly KNOWN-CONTRADICTED; T_best 877-06-07 lies inside lunar m5 877 +-400 d -> KNOWN-CONFIRMED (weak, vis-only)
 - add byzantine-009 (812, Zonaras; likely halo/paraselene per record notes) as unscanned UNMATCHED event E812"""
import csv, shutil, os
D = '/mnt/project-files/comets/matches/'
raw = D + 'code/match-700-899_raw.csv'
if not os.path.exists(raw): shutil.copy(D + 'match-700-899.csv', raw)
rows = list(csv.DictReader(open(raw, encoding='utf-8')))
cols = list(rows[0].keys())
out = []
for r in rows:
    if r['event_id'] == 'E877' and r['comet'].startswith('153P') and r['classification'] == 'KNOWN-CONTRADICTED':
        r['classification'] = 'KNOWN-CONFIRMED'
        r['notes'] += '; WEAK: visibility-only record (no position), so confirmation is only "not excluded" (153P geometry allows naked-eye visibility in lunar m5 877 for T 877-05-12..08-12 at mag<=4; see code/match-700-899_diag877.py); reclassified from KNOWN-CONTRADICTED (year-string bug)'
    if r['event_id'] == 'E815' and not out or True:
        pass
    out.append(r)
    if r['event_id'] == 'E773' and not any(x['event_id'] == 'E812' for x in out):
        pass
# insert E812 after last E773 row
i = max(k for k, r in enumerate(out) if r['event_id'] == 'E773') + 1
out.insert(i, dict(event_id='E812', record_ids='byzantine-009', date_first='0812', date_last='0813', cultures='Byzantine (Zonaras; Theophanes AM 6305)',
                   positions_used='none (shapes incl. headless man)', comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', n_obs_total='0',
                   window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref='',
                   notes='not scanned: year-only, no position; record notes suggest halo/paraselene (two "moons"); no 812-813 East Asian comet'))
with open(D + 'match-700-899.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(out)
print(len(out), 'rows')
