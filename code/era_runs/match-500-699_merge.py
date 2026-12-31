"""Build final ../match-500-699.csv = code/match-500-699_v1.csv (original full scan, 03:08 UTC)
+ code/match-500-699_supp.csv (E500-08, E500-32 rescans with Byzantine obs; new E500-54)
+ manual rows from match-500-699_diag607.py (Halley 607 path-only) and match-500-699_c1743.py (C/1743 X1 676)
+ records2 ids appended to existing events (same object, no new position constraint)."""
import csv
D = '/mnt/project-files/comets/matches/'
cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
v1 = list(csv.DictReader(open(D + 'code/match-500-699_v1.csv', encoding='utf-8')))
supp = list(csv.DictReader(open(D + 'code/match-500-699_supp.csv', encoding='utf-8')))
ADD = {'E500-03': ('byzantine-006;byzantine-013;syriac-013;persian-ottoman-other-013', 'Byzantine; Syriac; Syriac-Arabic'),
       'E500-04': ('byzantine-007', 'Byzantine (Malalas, 531)'),
       'E500-33': ('syriac-001;syriac-002', 'Syriac'),
       'E500-45': ('syriac-003', 'Syriac (Michael, 677)'),
       'E500-47': ('syriac-009;syriac-010', 'Syriac'),
       'E500-49': ('syriac-011;syriac-012', 'Syriac')}
rescanned = {'E500-08', 'E500-32'}
out = []
order = []
for r in v1:
    e = r['event_id']
    if e not in order: order.append(e)
    if e in rescanned: continue
    if e in ADD:
        r['record_ids'] += ';' + ADD[e][0]; r['cultures'] += '; ' + ADD[e][1]
    if e == 'E500-24' and r['classification'] == 'UNMATCHED':
        r.update(comet='1P/Halley', return_n='18', T_best='+0607-04-19.00', T_range_fit='+0607-03-11..+0607-05-26 (path-only, 4 of 5); 5/5: +0607-03-12..03-22, +0607-04-08..05-02',
                 n_obs_ok='5', n_obs_total='5', window_fraction='0.0687', peak_mag='-0.2',
                 classification='KNOWN-CONFIRMED',
                 notes='PATH-ONLY confirmation: dated scan (壁 02-28, 奎 03-13, W 04-04, 太微 06) fails for every T (dated positions ~20 deg W of model at lit T 607-03-15; 04-04 "west" is a morning position in model). '
                       'Asterism sequence 奎->大陵->五車->北河->太微 with loose dates (tol 25-45 d, mag<=6-7 late) fits 5/5 for T 607-03-12..03-22 and 04-08..05-02, incl. lit T 607-03-15 (close approach ~0.08 AU mid/late April). '
                       'Recorded dates likely refer to different phases/objects (cn-medieval-133 "west" + 200 d suggests a second object). N-body orientation from match-500-699_nbody_cache.json (nominal T +0607-05-11). See code/match-500-699_diag607.py.')
    if e == 'E500-45' and r['classification'] == 'UNMATCHED':
        r.update(comet='C/1743 X1 (Great comet, de Cheseaux)', return_n='3', T_best='+0676-10-15.00', T_range_fit='+0676-09-27..+0676-11-18',
                 n_obs_ok='5', n_obs_total='5', window_fraction='1.36e-04', peak_mag='-2.0',
                 classification='KNOWN-CONFIRMED',
                 notes='orbit from orbits/predicted_returns_historic.csv (n=3, nominal T +0677-06-19.75, 3sig 189..1258; N-body angles), M1=0.5 (literature). '
                       '5/5 obs fit T 676-09-27..11-18 incl. lit T~676-11-04 (Meyer & Kronk 2025). Needs M1<=2: with default M1=6 no fit, M1=4 only 3/5. See code/match-500-699_c1743.py + _c1743_out.txt.')
    out.append(r)
for r in supp:
    if r['event_id'] not in order: order.append(r['event_id'])
    out.append(r)
out.sort(key=lambda r: order.index(r['event_id']))
with open(D + 'match-500-699.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(out)
print(len(out), 'rows', len(order), 'events')
