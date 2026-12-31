"""Finalize match-1000-1099: code/match-1000-1099_fits.json (+ _fits_supp.json) -> matches/match-1000-1099.csv
No new scans. Rules: keep a candidate if it fits geometrically with >= min_ok obs AND some matching T gives m<=4
(ok_days_mag>0); drop periodic comets whose T is >180 d from their N-body passage (Halley: literature T);
drop fits whose best-T position is below the observer's horizon (Dec < -50). Grade A/B/C in notes.
Run: python3 match-1000-1099_finalize.py"""
import sys, os, json, csv, re, importlib.util, collections, shutil
D = '/mnt/project-files/comets/matches/'
os.makedirs('/tmp/m10', exist_ok=True)
if not os.path.exists('/tmp/m10/periodic.json'): shutil.copy(D + 'code/match-1000-1099_periodic.json', '/tmp/m10/periodic.json')
spec = importlib.util.spec_from_file_location('r10', D + 'code/match-1000-1099_run.py')
r10 = importlib.util.module_from_spec(spec); spec.loader.exec_module(r10)
import astro
EV = {e['id']: e for e in r10.EVENTS}
HANOI = dict(lat=21.0, lon=105.8)
for e in [dict(id='E1000-46', recs='vietnam-012;vietnam-013', d0='1098-08-29', d1='1098-09-27', cultures='Vietnamese',
               positions='no position (lunar 8th month)', obs=[r10.O('1098-09-12', HANOI, date_tol_days=14)], min_ok=None, end=None, kind='vis', note='', lit={}),
          dict(id='E1000-47', recs='deep-goryeo-009', d0='1032-10-01', d1='1032-10-30', cultures='Korean', positions='no position ("like a comet")',
               obs=[r10.O('1032-10-15', r10.KAESONG, date_tol_days=14)], min_ok=None, end=None, kind='vis', note='Low-confidence "like a comet" (如彗); 3 months after E1000-14 (1032-07 NE dawn).', lit={}),
          dict(id='E1000-48', recs='rus-slavic-006', d0='1028', d1='1028', cultures="Rus'", positions='none ("serpent sign", year only)', obs=[], min_ok=None, end=None,
               kind='skip', note='Year-only "znamenie zmievo" (serpent sign), low confidence: not scanned (no date or position to constrain).', lit={}),
          dict(id='E1000-49', recs='rus-slavic-009', d0='1091', d1='1091', cultures="Rus'", positions='none ("serpent" falling from sky)', obs=[], min_ok=None, end=None,
               kind='skip', note='Falling "zmii": bolide/meteor, not a comet; not scanned.', lit={})]:
    EV[e['id']] = e
ADD = {'E1000-05': 'deep-goryeo-002;syriac-008', 'E1000-07': 'deep-goryeo-003;deep-goryeo-004', 'E1000-10': 'deep-goryeo-005;insular-004',
       'E1000-11': 'deep-goryeo-006', 'E1000-12': 'deep-goryeo-007', 'E1000-13': 'deep-goryeo-008', 'E1000-18': 'deep-goryeo-010',
       'E1000-20': 'deep-goryeo-011;deep-goryeo-012', 'E1000-23': 'deep-goryeo-013', 'E1000-28': 'deep-goryeo-014', 'E1000-29': 'deep-goryeo-015',
       'E1000-30': 'deep-goryeo-016', 'E1000-32': 'rus-slavic-007;rus-slavic-008;deep-goryeo-017;byzantine-010', 'E1000-35': 'deep-goryeo-018',
       'E1000-36': 'deep-goryeo-019', 'E1000-37': 'deep-goryeo-020', 'E1000-38': 'deep-goryeo-021', 'E1000-42': 'deep-goryeo-022;deep-goryeo-023',
       'E1000-43': 'deep-goryeo-024', 'E1000-45': 'deep-goryeo-025'}
ADDCULT = {'E1000-10': 'Irish', 'E1000-05': 'Syriac', 'E1000-32': "Rus';Byzantine"}
SN = {'E1000-05': 'SN 1006 (Lupus): object stationary for ~3 yr - not a comet', 'E1000-25': 'SN 1054 (Crab): stationary 643 d - not a comet'}
NOVA = {'E1000-35', 'E1000-37'}
KREUTZ = ('1882 R1', '1843 D1', 'Ikeya-Seki', 'Pereyra', '1970 K1')
PER = json.load(open(D + 'code/match-1000-1099_periodic.json'))
LIT_T = {'1P/Halley': astro.parse_date('1066-03-20.9')}
fits = dict(json.load(open(D + 'code/match-1000-1099_fits.json')))
fits.update(dict(json.load(open(D + 'code/match-1000-1099_fits_supp.json'))))
# per-obs positions at best T from the details file
det = {}; key = None; cnt = 0
for line in open(D + 'code/match-1000-1099_details.txt', encoding='utf-8'):
    m = re.match(r'^### (\S+) x (.*) n=(\d+)  window', line)
    if m: key = (m.group(1), m.group(2), int(m.group(3))); det[key] = []; cnt = 0; continue
    if key and line.startswith('  T in ['): cnt += 1; continue
    m = re.match(r'^     (.*): RA\s+([\d.]+) Dec\s+([+-][\d.]+) \(of date; (\S+)\)\s+m=(\S+) elong=(\d+)', line)
    if m and key and cnt == 1: det[key].append(f"{m.group(1)}: RA{float(m.group(2)):.0f} Dec{float(m.group(3)):+.0f} {m.group(4)} m{m.group(5)} el{m.group(6)}")
def npos(e): return sum(1 for o in e['obs'] if (o.mansion or o.asterism or o.ra is not None or o.ra_range or o.dec_range))
cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
rows = []; log = []
for eid in sorted(EV, key=lambda k: int(k.split('-')[1])):
    e = EV[eid]
    base = dict(event_id=eid, record_ids=e['recs'] + (';' + ADD[eid] if eid in ADD else ''), date_first=e['d0'], date_last=e['d1'],
                cultures=e['cultures'] + (';' + ADDCULT[eid] if eid in ADDCULT else ''), positions_used=e['positions'], n_obs_total=len(e['obs']))
    fl = fits.get(eid, [])
    keep = []; geo_only = []
    for f in fl:
        T = astro.parse_date(f['T'].lstrip('+'))
        if f['name'] in PER:
            Tref = LIT_T.get(f['name']) or PER[f['name']][f['n'] - 1]['T']
            if abs(T - Tref) > 180:
                log.append(f"{eid} {f['name']} n={f['n']} T {f['T'][:11]}: {abs(T-Tref):.0f} d from passage {astro.fmt_jd(Tref)} -> dropped"); continue
        pos = det.get((eid, f['name'], f['n']), [])
        decs = [float(re.search(r'Dec([+-]\d+)', p).group(1)) for p in pos]
        if decs and min(decs) < -50:
            log.append(f"{eid} {f['name']} n={f['n']} T {f['T'][:11]}: best-T Dec {min(decs):.0f} below horizon -> dropped"); continue
        if f['ok_days_mag'] <= 0:
            if f['brightest'] <= 6: geo_only.append(f"{f['name']} n={f['n']} T~{f['T'][:11]} brightest m={f['brightest']:.1f}")
            continue
        keep.append((f, pos))
    if eid in SN or e['kind'] == 'skip' or not keep:
        note = SN.get(eid) or e['note']
        if eid in SN: note += f"; {len(keep)} geometric+magnitude fits ignored (stationary object)"
        if geo_only and eid not in SN: note += ('; ' if note else '') + 'geometry-only fits failing m<=4 (M1 mostly default 6): ' + '; '.join(geo_only)
        cls = 'UNMATCHED'; ref = ''
        if e['lit'].get('1P/Halley'): cls, ref = 'KNOWN-CONTRADICTED', e['lit']['1P/Halley']
        if e['kind'] == 'skip': note = 'not scanned: ' + note
        rows.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0, window_fraction='', peak_mag='',
                         classification=cls, literature_ref=ref, notes='grade=-; ' + note))
        continue
    np_ = npos(e); dur = r10.jd(e['d1']) - r10.jd(e['d0']) if len(e['d1']) == 10 and len(e['d0']) == 10 else 0
    for f, pos in keep:
        flags = []
        if f['endmag'] is not None and f['endmag'] > 6 and dur > 5: flags.append(f"duration-inconsistent (m {f['endmag']:.1f} at last date)")
        if any(k in f['name'] for k in KREUTZ): flags.append('Kreutz-group orientation: equally a fit for any Kreutz sungrazer')
        if eid in NOVA: flags.append('recurs at the same place 1073/1074: nova candidate, comet fit unlikely')
        if e['kind'] == 'vis' or np_ == 0: g = 'C'; flags.insert(0, 'WEAK: no position (date/sky only)')
        elif np_ >= 2 and f['n_ok'] >= 2 and f['frac'] < 1e-3 and f['peak'] <= 4 and not flags[:1] == [] and False: g = 'A'
        else:
            okpos = np_ - sum(1 for lab in f['failed'] for o in e['obs'] if o.label == lab and (o.mansion or o.asterism or o.ra is not None or o.ra_range or o.dec_range))
            dur_bad = any(x.startswith('duration') for x in flags)
            g = 'A' if (okpos >= 2 and f['n_ok'] == len(e['obs']) and f['frac'] < 1e-3 and f['peak'] <= 4 and not dur_bad) else 'B'
            if eid in NOVA: g = 'C'
        cls = 'NEW-CANDIDATE'; ref = ''
        if f['name'] in e['lit']:
            cls, ref = 'KNOWN-CONFIRMED', e['lit'][f['name']] + '; literature_known_ids.csv'
            if f['name'] == '1P/Halley': g = 'A'
        elif eid == 'E1000-20' and any(k in f['name'] for k in KREUTZ):
            ref = 'lead: Kreutz C/1882 R1-C previous return ~1042 (RESUME_TASKS); C/1963 R1 Pereyra 1041 proposed (Hasegawa & Nakano 2001; Sekanina) - Pereyra itself fails m<=4 here'
        elif eid == 'E1000-26' and 'Wilk' in f['name']: ref = 'lead: C/1930 F1 Wilk n=2 ~1056 (RESUME_TASKS)'
        elif eid == 'E1000-34' and 'Kaho' in f['name']: ref = 'lead: C/1936 O1 Kaho-Kozik-Lis ~1071'
        notes = [f"grade={g}"] + flags
        if f['failed']: notes.append('failed: ' + '; '.join(f['failed']))
        if pos: notes.append('obs at T_best: ' + ' | '.join(pos))
        notes.append(f"geometry-fit T total {f['ok_days']:.2f} d, with m<=4 {f['ok_days_mag']:.2f} d; brightest m {f['brightest']:.1f} at {f['T_bright'][:11]}; "
                     f"end-date m {'' if f['endmag'] is None else round(f['endmag'],1)}; 3sig window {f['win_lo']}..{f['win_hi']}; M1 src {f['M1src']}")
        if e['note']: notes.append(e['note'])
        rows.append(dict(base, comet=f['name'], return_n=f['n'], T_best=f['T'], T_range_fit=f['Trange'], n_obs_ok=f['n_ok'],
                         window_fraction=f"{f['frac']:.2e}", peak_mag=f"{f['peak']:.1f}", classification=cls, literature_ref=ref, notes='; '.join(notes)))
rows.sort(key=lambda r: (int(r['event_id'].split('-')[1]), r['classification'] != 'KNOWN-CONFIRMED', r['notes'][:7], float(r['window_fraction'] or 9)))
with open(D + 'match-1000-1099.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)
open(D + 'code/match-1000-1099_finalize_dropped.txt', 'w').write('\n'.join(log) + '\n')
print('\n'.join(log)); print(len(rows), collections.Counter(r['classification'] for r in rows), collections.Counter(r['notes'][:7] for r in rows))
