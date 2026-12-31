"""match-fixdates: filter + classify /tmp/match-fixdates_raw.csv (from match-fixdates_match.py) -> matches/match-fixdates.csv
Visibility filter: drop a fit if any observation it relies on has max altitude (90-|lat-dec|) < 10 deg at the event site
(match.py mansion tests constrain RA only, so south-polar positions can 'fit' a mansion).
Strength rule (brief 2026-12-15): NEW-CANDIDATE is STRONG only if >= 3 independent POSITIONAL observations fit
(mansion/asterism/RA-Dec; direction-only 'east at dawn' does not count), otherwise WEAK. Strength is the first token of notes.
"""
import csv, re
LAT = {'FD-1041': 34.8, 'FD-1051': 33.3, 'FD-1264': 30.25, 'FD-1402': 37.57, 'FD-0233': 34.35, 'FD-0153': 34.3,
       'FD-0458': 40.1, 'FD-1210': 39.9, 'FD-1221': 37.97, 'FD-1579': 37.57}
POSLABELS = {'FD-1041': ['cn-song-040'], 'FD-1264': ['cn-song-125', 'west-119', 'india-tibet-012/pers-012'],
             'FD-1402': ['korea-193'], 'FD-0458': ['cn-medieval-094'], 'FD-1210': ['cn-song-107'], 'FD-1221': ['korea-japan-116'],
             'FD-1579': ['korea-japan-349']}
LIT_OK = {('FD-1041', 'C/1963 R1 (Pereyra)')}
rows = list(csv.DictReader(open('/tmp/match-fixdates_raw.csv', encoding='utf-8')))
cols = list(rows[0].keys())
out, dropped = [], []
for r in rows:
    if r['classification'] == 'UNMATCHED':
        out.append(r); continue
    decs = [float(x) for x in re.findall(r'Dec([+-]\d+)', r['notes'])]
    lat = LAT[r['event_id']]
    if any(90 - abs(lat - d) < 10 for d in decs):
        dropped.append(f"{r['event_id']} {r['comet']} n={r['return_n']}: Dec {decs} not above 10 deg alt at lat {lat}")
        continue
    failed = re.search(r'failed: ([^;]*);', r['notes']).group(1)
    npos = sum(1 for lab in POSLABELS.get(r['event_id'], []) if lab not in failed)
    if (r['event_id'], r['comet']) in LIT_OK:
        r['classification'] = 'KNOWN-CONFIRMED'
    else:
        r['classification'] = 'NEW-CANDIDATE'
        strength = 'STRONG' if npos >= 3 else 'WEAK'
        r['notes'] = f'{strength} ({npos} positional obs fit); ' + r['notes']
    out.append(r)
# events left with no surviving fit -> UNMATCHED row
for eid in sorted({r['event_id'] for r in rows}):
    if not any(o['event_id'] == eid for o in out):
        base = next(r for r in rows if r['event_id'] == eid)
        u = {k: base[k] for k in ('event_id', 'record_ids', 'date_first', 'date_last', 'cultures', 'positions_used', 'n_obs_total', 'literature_ref')}
        u.update(comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', window_fraction='', peak_mag='', classification='UNMATCHED',
                 notes='all scan fits rejected by visibility filter (object below 10 deg altitude)')
        out.append(u)
# event-level comments
EXTRA = {
 'FD-1041': 'Kreutz C/1882 R1-C/D fit 3/3 obs (only 1 positional) - see leads/kreutz.md (1042 nominal); Pereyra fits Song 星 + Korean Aug but not Korean Nov.',
 'FD-1402': 'C/1402 D1 was a daylight comet; candidate peak mags (2.6-3.6, except C/1843 D1 -6.9 at elong 3) mostly inconsistent with that brilliance.',
 'FD-0233': 'direction-only record (east): any fit is non-specific.', 'FD-0153': 'direction-only record (west): any fit is non-specific.',
}
for r in out:
    if r['event_id'] in EXTRA and r['classification'] != 'UNMATCHED':
        r['notes'] = r['notes'] + ' | ' + EXTRA[r['event_id']]
out.sort(key=lambda r: (r['event_id'], r['classification'], r['comet'], r['return_n']))
with open('/mnt/project-files/comets/matches/match-fixdates.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
print(len(out), 'rows;', len(dropped), 'dropped'); print('\n'.join(dropped))
