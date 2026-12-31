"""match-300-499: classify match-300-499_unclassified.csv -> matches/match-300-499.csv (no new scans).
Run: cd /mnt/project-files/comets/orbits/code && python3 /mnt/project-files/comets/matches/code/match-300-499_classify.py"""
import sys, csv, re, collections, importlib.util
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
D = '/mnt/project-files/comets/matches/'
exec(open(D + 'code/match-300-499_classify_common.py').read())
spec = importlib.util.spec_from_file_location('r300', D + 'code/match-300-499_run.py')
r300 = importlib.util.module_from_spec(spec); spec.loader.exec_module(r300)
EV = {e['id']: e for e in r300.EVENTS}

KZ = 'Hasegawa 1979/1980; England 2002 Kreutz-suspect list (literature_known_ids.csv; proposed)'
LIT = {
    'E20': {'1P/Halley': '1P/Halley T 374-02-16 (Yeomans & Kiang 1981; established)'},
    'E49': {'1P/Halley': '1P/Halley T 451-06-28 (Yeomans & Kiang 1981; established)'},
    'E17': {'KREUTZ': 'Kreutz fragments X/363 (Sekanina & Kracht 2022; proposed)'},
    'E04': {'KREUTZ': 'Kreutz suspect 302 - ' + KZ},
    'E14': {'KREUTZ': 'Kreutz suspect 349 - ' + KZ},
}
NOTCOMET = {'E18': 'stationary 5 months: nova candidate', 'E24': 'stationary ~3 months: SN 386 candidate',
            'E27': 'stationary 8 months: SN 393 candidate', 'E53': 'meteor shower', 'E51': 'probably fireball',
            'E55': 'white vapour: possibly zodiacal light/aurora', 'E56': 'white vapour: possibly zodiacal light/aurora'}

rows_in = list(csv.DictReader(open(D + 'match-300-499_unclassified.csv', encoding='utf-8')))
out = []
for r in rows_in:
    eid = r['event_id']; e = EV[eid]
    obs = [alts[0] for alts in e['obs']]
    lit = LIT.get(eid, {})
    if not r['comet']:
        r['classification'] = 'UNMATCHED'
        if eid in NOTCOMET:
            r['notes'] = f"likely not a comet ({NOTCOMET[eid]}); " + r['notes']
        out.append(r); continue
    m = re.search(r'failed: (.*?); frac of', r['notes'])
    failed = []
    if m:
        labs = sorted({o.label for o in obs}, key=len, reverse=True)
        s = m.group(1)
        for lab in labs:
            if lab in s:
                failed.append(lab); s = s.replace(lab, '')
    tag, npos, why = strength(obs, failed, r['n_obs_ok'], r['n_obs_total'])
    cls, ref = classify(r['comet'], lit)
    r['classification'] = cls
    if ref:
        r['literature_ref'] = ref
    pre = [f"strength={tag} ({why})"]
    if is_kreutz(r['comet']):
        pre.append('Kreutz-group geometry: fit is not specific to this Kreutz member')
    if eid in NOTCOMET:
        pre.append(f'likely not a comet ({NOTCOMET[eid]})');
    if not [o for o in obs if is_positional(o)]:
        pre.append('no stellar position: date/brightness/direction only')
    r['notes'] = '; '.join(pre) + '; ' + r['notes']
    out.append(r)

# KNOWN-CONTRADICTED: literature link to a comet in our set that does not fit
for eid, lit in LIT.items():
    for key, ref in lit.items():
        if key == 'KREUTZ':
            continue
        if not any(r['event_id'] == eid and key in r['comet'] for r in out):
            base = next(r for r in out if r['event_id'] == eid)
            out.append(dict(base, comet=key, return_n='', T_best='', T_range_fit='', n_obs_ok='', window_fraction='',
                            peak_mag='', classification='KNOWN-CONTRADICTED', literature_ref=ref,
                            notes='literature-linked comet does not satisfy the positions'))

order = {e['id']: i for i, e in enumerate(r300.EVENTS)}
rank = {'KNOWN-CONFIRMED': 0, 'KNOWN-CONTRADICTED': 1, 'NEW-CANDIDATE': 2, 'UNMATCHED': 3}
out.sort(key=lambda r: (order[r['event_id']], rank[r['classification']], 'strength=WEAK' in r['notes'],
                        float(r['window_fraction'] or 9)))
cols = r300.FIELDS
with open(D + 'match-300-499.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
c = collections.Counter(r['classification'] for r in out)
s = collections.Counter(r['notes'].split(' ')[0] for r in out if r['classification'] == 'NEW-CANDIDATE')
print(len(out), dict(c), dict(s))
for r in out:
    if r['classification'] != 'UNMATCHED' and ('STRONG' in r['notes'][:16] or r['classification'].startswith('KNOWN')):
        print(r['event_id'], r['comet'], r['return_n'], r['T_best'][:12], r['n_obs_ok'], '/', r['n_obs_total'], r['window_fraction'], r['classification'], r['notes'][:70])
print('UNMATCHED:', ' '.join(r['event_id'] for r in out if r['classification'] == 'UNMATCHED'))
