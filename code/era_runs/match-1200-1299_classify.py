"""match-1200-1299 (writer, stands in for the planned match-1200-1299_write.py): classify
code/match-1200-1299_results.json (v2 scan, 2026-12-15 06:47) -> matches/match-1200-1299.csv. No new scans.
Run: cd /mnt/project-files/comets/orbits/code && python3 /mnt/project-files/comets/matches/code/match-1200-1299_classify.py"""
import sys, csv, json, collections
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
D = '/mnt/project-files/comets/matches/'
exec(open(D + 'code/match-300-499_classify_common.py').read())
g = {}
exec(open(D + 'code/match-1200-1299_run.py').read().split("if __name__ == '__main__':")[0], g)
EVENTS, UNTEST, astro = g['EVENTS'], g['UNTESTABLE'], g['astro']
RES = json.load(open(D + 'code/match-1200-1299_results.json'))

CULT = [('cn-ming', 'Chinese'), ('cn-song', 'Chinese'), ('deep-goryeo', 'Korean'), ('west', 'Western/Arabic'), ('vietnam', 'Vietnamese'),
        ('rus-slavic', "Rus'"), ('persian-ottoman-other', 'Persian'), ('india-tibet', 'Indian/Tibetan'), ('arabic', 'Arabic'), ('continental', 'European'), ('insular', 'Insular'), ('syriac', 'Syriac'), ('byzantine', 'Byzantine'), ('armenian-georgian', 'Armenian/Georgian')]
def cultures(recs, obs):
    s = []
    for rid in recs.split(';'):
        if rid.startswith('korea-japan'):
            c = 'Japanese' if any(o.lat == 35.0 and o.label.startswith(('kj-' + rid.split('-')[-1])) for o in obs) else 'Korean/Japanese'
        else:
            c = next((v for k, v in CULT if rid.startswith(k)), rid.rsplit('-', 1)[0])
        if c not in s: s.append(c)
    return ';'.join(s)

LIT = {'E1222': {'1P/Halley': '1P/Halley T 1222-09-28 (Yeomans & Kiang 1981; established)'},
       'E1273a': {'153P/Ikeya-Zhang': '153P/Ikeya-Zhang 1273 (Hasegawa & Nakano, cited on Wikipedia 153P; proposed, T not given)'}}
NOTE = {'E1203': 'nova-like guest star', 'E1224': 'nova-like guest star', 'E1240b': 'nova-like guest star',
        'E1230': 'lead C/1882 R1-A ~1230 does not fit (see code/match-1100-1199_leads.txt)',
        'E1273b': 'lead 153P n=2: does not fit (max 0/4; see code/match-1100-1199_leads.txt)',
        'E1264': 'C/1264 N1 = C/1556 D1 link (disputed) not testable: neither orbit in elements.csv'}
cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
fmt = lambda j: astro.fmt_jd(j)[:11].strip().lstrip('+')
out = []
for eid, ev in EVENTS.items():
    obs = ev['obs']; jds = [o.jd_ut() for o in obs]
    base = dict(event_id=eid, record_ids=ev['rec'], date_first=fmt(min(jds)), date_last=fmt(max(jds)),
                cultures=cultures(ev['rec'], obs), positions_used=' | '.join(o.label for o in obs), n_obs_total=len(obs))
    lit = LIT.get(eid, {})
    extra = [NOTE[eid]] if eid in NOTE else []
    fits = RES.get(eid)
    if fits is None:
        raise SystemExit(f'{eid} missing from results json - rerun match-1200-1299_run.py {eid}')
    if not fits:
        out.append(dict(base, classification='UNMATCHED', literature_ref='; '.join(lit.values()),
                        notes='; '.join(extra + ['no orbit in set fits', ev['note']]))); continue
    for f in fits:
        tag, npos, why = strength(obs, f['failed'], f['n_ok'], f['n_tot'])
        cls, ref = classify(f['comet'], lit)
        pre = [f'strength={tag} ({why})']
        if is_kreutz(f['comet']): pre.append('Kreutz-group geometry: fit is not specific to this Kreutz member')
        if not any(is_positional(o) for o in obs): pre.append('no stellar position: date/direction only')
        det = ' / '.join(f"{o[0]}: RA{o[1]} Dec{o[2]} {o[3]} m{o[4]} el{o[5]}" for o in f['obs'])
        out.append(dict(base, comet=f['comet'], return_n=f['n'], T_best=f['T_best'], T_range_fit=f"{f['T_range']} ({f['n_intervals']} int., {f['matched_days']:.1f} d)",
                        n_obs_ok=f['n_ok'], window_fraction=f"{f['window_fraction']:.2e}", peak_mag=f"{f['peak_mag']:.1f}",
                        classification=cls, literature_ref=ref,
                        notes='; '.join(pre + extra + [f"naked_eye={f['naked']}; T_nbody {f['Tnom'][:12]}; failed={','.join(f['failed']) or '-'}; {det}", ev['note']])))
    for key, ref in lit.items():
        if not any(key in f['comet'] for f in fits):
            out.append(dict(base, comet=key, classification='KNOWN-CONTRADICTED', literature_ref=ref, notes='literature-linked comet does not fit'))
for eid, u in UNTEST.items():
    out.append(dict(event_id=eid, record_ids=u['rec'], date_first=u['d1'], date_last=u['d2'], cultures=u['cult'], positions_used='',
                    n_obs_total=0, classification='UNMATCHED', notes='not testable: ' + u['note']))
rank = {'KNOWN-CONFIRMED': 0, 'KNOWN-CONTRADICTED': 1, 'NEW-CANDIDATE': 2, 'UNMATCHED': 3}
out.sort(key=lambda r: (r['date_first'], r['event_id'], rank[r['classification']], 'strength=WEAK' in r.get('notes', ''), float(r.get('window_fraction') or 9)))
with open(D + 'match-1200-1299.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(out)
print(len(out), dict(collections.Counter(r['classification'] for r in out)),
      dict(collections.Counter(r['notes'].split(' ')[0] for r in out if r['classification'] == 'NEW-CANDIDATE')))
for r in out:
    if r['classification'].startswith('KNOWN') or 'strength=STRONG' in r['notes'][:16]:
        print(r['event_id'], r.get('comet'), r.get('return_n'), str(r.get('T_best'))[:12], r.get('n_obs_ok'), '/', r['n_obs_total'], r.get('window_fraction'), r['classification'], r['notes'][:60])
print('UNMATCHED:', ' '.join(r['event_id'] for r in out if r['classification'] == 'UNMATCHED'))
