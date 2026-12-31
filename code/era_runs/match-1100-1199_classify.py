"""match-1100-1199: classify code/match-1100-1199_raw.json (v2 scan, 2026-12-15 06:47) -> matches/match-1100-1199.csv.
No new scans. Run: cd /mnt/project-files/comets/orbits/code && python3 /mnt/project-files/comets/matches/code/match-1100-1199_classify.py"""
import sys, csv, json, collections
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
D = '/mnt/project-files/comets/matches/'
exec(open(D + 'code/match-300-499_classify_common.py').read())
g = {}
exec(open(D + 'code/match-1100-1199_run.py').read().split('# ---- candidates')[0], g)
EV = {e['id']: e for e in g['EV']}
# record added at classification time (not in the v2 scan; adds no position)
ADD = {'E1106': ('insular-010', 'Welsh'), 'E1108': ('arabic-017', 'Arabic (Maghrib)'), 'E1145': ('arabic-020', 'Arabic (Sibt)')}

KREF = 'X/1106 C1 Kreutz: Sekanina & Chodas 2007 / Sekanina 2025 -> C/1843 D1 (proposed); Marsden 1967 -> C/1882 R1 & C/1965 S1 (disputed)'
LIT = {'E1106': {'KREUTZ': KREF},
       'E1138': {'KREUTZ': 'Kreutz 1138 (Ho 403): Sekanina & Chodas 2007; Sekanina 2025 -> C/1882 R1 & C/1965 S1 parent (proposed)'},
       'E1145': {'1P/Halley': '1P/Halley 1145 (T 1145-04-18): Yeomans & Kiang 1981 (established)'}}
NOTCOMET = {'E1181': 'SN 1181 (stationary 185 d)', 'E1138a': 'stationary guest star', 'E1139': 'guest star, stationary',
            'E1143': 'possibly aurora', 'E1166': 'faint guest star'}
LEADNOTE = {'E1110': '273P/Pons-Gambart (proposed link, Hasegawa & Nakano 1995) is not in orbits/elements.csv: cannot be tested',
            'E1147': 'lead C/1882 R1-B ~1146: does not fit (max 1/4 obs, see code/match-1100-1199_leads.txt)'}

rows = json.load(open(D + 'code/match-1100-1199_raw.json'))
out = []
for r in rows:
    r = {k: v for k, v in r.items() if not k.startswith('_')}
    eid = r['event_id']; e = EV[eid]
    if eid in ADD:
        r['record_ids'] += ';' + ADD[eid][0]; r['cultures'] += ';' + ADD[eid][1]
    lit = LIT.get(eid, {})
    extra = []
    if eid in NOTCOMET: extra.append(f'likely not a comet ({NOTCOMET[eid]})')
    if eid in LEADNOTE: extra.append(LEADNOTE[eid])
    if not r['comet']:
        r['classification'] = 'UNMATCHED'
        r['notes'] = '; '.join(extra + [r['notes']])
        out.append(r); continue
    fs = r['notes'].split('failed=')[1].split('; ')[0] if 'failed=' in r['notes'] else ''
    failed = [o.label for o in e['obs'] if o.label in fs]
    tag, npos, why = strength(e['obs'], failed, r['n_obs_ok'], r['n_obs_total'])
    cls, ref = classify(r['comet'], lit)
    r['classification'] = cls
    if ref: r['literature_ref'] = ref
    pre = [f'strength={tag} ({why})']
    if is_kreutz(r['comet']): pre.append('Kreutz-group geometry: fit is not specific to this Kreutz member')
    if not any(is_positional(o) for o in e['obs']): pre.append('no stellar position: date/direction only')
    r['notes'] = '; '.join(pre + extra + [r['notes']])
    out.append(r)
# untestable record found at classification time (records2/arabic.csv, written 11:51)
out.append(dict(event_id='E1144a', record_ids='arabic-019', date_first='1144', date_last='1144', cultures='Arabic (Sibt ibn al-Jawzi)',
                positions_used='', comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', n_obs_total=0, window_fraction='',
                peak_mag='', classification='UNMATCHED', literature_ref='',
                notes='not testable: 538 AH (1143-44) comet at Baghdad, 10 days, year only; possibly Halley 1145 misdated by one AH year (cf. west-116, arabic-020)'))
EV['E1144a'] = dict(id='E1144a', obs=[])
for eid, lit in LIT.items():
    for key, ref in lit.items():
        if key != 'KREUTZ' and not any(r['event_id'] == eid and key in r['comet'] for r in out):
            base = next(r for r in out if r['event_id'] == eid)
            out.append(dict(base, comet=key, return_n='', T_best='', T_range_fit='', n_obs_ok='', window_fraction='', peak_mag='',
                            classification='KNOWN-CONTRADICTED', literature_ref=ref, notes='literature-linked comet does not fit'))
order = {k: i for i, k in enumerate(EV)}; order['E1144a'] = order['E1144v'] + 0.5
rank = {'KNOWN-CONFIRMED': 0, 'KNOWN-CONTRADICTED': 1, 'NEW-CANDIDATE': 2, 'UNMATCHED': 3}
out.sort(key=lambda r: (order[r['event_id']], rank[r['classification']], 'strength=WEAK' in r['notes'], float(r['window_fraction'] or 9)))
cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
with open(D + 'match-1100-1199.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
print(len(out), dict(collections.Counter(r['classification'] for r in out)),
      dict(collections.Counter(r['notes'].split(' ')[0] for r in out if r['classification'] == 'NEW-CANDIDATE')))
for r in out:
    if r['classification'].startswith('KNOWN') or 'strength=STRONG' in r['notes'][:16]:
        print(r['event_id'], r['comet'], r['return_n'], str(r['T_best'])[:12], r['n_obs_ok'], '/', r['n_obs_total'], r['window_fraction'], r['classification'], r['notes'][:60])
print('UNMATCHED:', ' '.join(r['event_id'] for r in out if r['classification'] == 'UNMATCHED'))
