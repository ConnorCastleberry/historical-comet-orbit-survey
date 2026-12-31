"""Finalize match-900-999: raw (code/match-900-999_raw.csv from match-900-999_run.py, 03:05 run) -> matches/match-900-999.csv
Post-processing only (no new scans): adds records found after the run, drops physically impossible rows
(periodic comet T > 180 d from its known/N-body passage; position below the horizon of an E-Asian observer, Dec < -50),
recomputes window_fraction in sci. notation, adds grade + flags to notes. Run: python3 match-900-999_finalize.py"""
import csv, re, json, sys
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import astro
D = '/mnt/project-files/comets/matches/'
raw = list(csv.DictReader(open(D + 'code/match-900-999_raw.csv', encoding='utf-8')))
raw += list(csv.DictReader(open(D + 'code/match-900-999_raw_supp.csv', encoding='utf-8')))  # E0917 insular-005
runlog = open(D + 'code/match-900-999_runlog.txt', encoding='utf-8').read() + open(D + 'code/match-900-999_runlog_supp.txt', encoding='utf-8').read()
cache = json.load(open(D + 'code/match-900-999_nbody_cache.json'))
LIT_T = {('1P/Halley', 14): '912-07-18', ('1P/Halley', 13): '989-09-05'}
KREUTZ = ('1882 R1', '1843 D1', 'Ikeya-Seki', 'Pereyra', '1970 K1', '1887 B1', '1880 C1')
EXTRA = {'E0989': ('persian-ottoman-other-012;deep-goryeo-001', 'Copto-Arabic (Egypt)')}
EVINFO = {'E0905': 'Great comet of 905: only Donati (C/1855 L1) fits 3/4 (fails the 06-12 Xuanyuan tail-end obs).',
          'E0912alt': 'Halley fits only under the +60 d month-error hypothesis (1/2 obs); the recorded May dates contradict Halley (m~9, elong 15 deg).',
          'E0912': 'recorded dates 912-05-13/15: Halley at elong 15-17 deg, m~9 at T=912-07-18; see E0912alt (month-error hypothesis).',
          'E0975': 'Comet of 975 (C/975 P1): 83-day retrograde path to Dongbi not reproduced by any orbit in the set (all fits fail the end obs).'}
ONE_POS = {'E0947', 'E0998'}
def jd(s): return astro.parse_date(s.strip().lstrip('+'))
geo = {}
cur = None
for line in runlog.splitlines():
    m = re.match(r'^(E\d+\w*) ', line)
    if m: cur = m.group(1); continue
    m = re.search(r'geometry-only \(fails m<=limit\): (.*) n=(\d+) T~(\S+) peak m=(\S+)', line)
    if m and cur: geo.setdefault(cur, []).append(f"{m.group(1)} n={m.group(2)} T~{m.group(3)[:11]} m={m.group(4)}")
out = []; dropped = []
for r in raw:
    r = dict(r); eid = r['event_id']
    if eid in EXTRA:
        r['record_ids'] += ';' + EXTRA[eid][0]; r['cultures'] += ';' + EXTRA[eid][1]
    notes = r['notes']; flags = []
    if r['comet'] and r['T_best']:
        Tb = jd(r['T_best'])
        n = int(r['return_n'])
        if r['comet'] in cache:
            if (r['comet'], n) in LIT_T: Tref = jd(LIT_T[(r['comet'], n)]); src = 'literature T'
            else: Tref = min((p['T'] for p in cache[r['comet']]), key=lambda t: abs(t - Tb)); src = 'N-body passage'
            if abs(Tb - Tref) > 180:
                dropped.append(f"{eid} {r['comet']} n={n} T {r['T_best'][:11]}: {abs(Tb-Tref):.0f} d from {src} {astro.fmt_jd(Tref)} -> impossible, dropped")
                continue
        decs = [int(x) for x in re.findall(r'Dec([+-]\d+)', notes)]
        if decs and min(decs) < -50:
            dropped.append(f"{eid} {r['comet']} n={n} T {r['T_best'][:11]}: position Dec {min(decs)} never rises for the observer -> dropped")
            continue
        m = re.search(r'total ([\d.]+) d', r['T_range_fit']); w = re.search(r'window ([+-]?\d+-\d+-\d+)\.\.([+-]?\d+-\d+-\d+)', notes)
        if m and w:
            r['window_fraction'] = f"{float(m.group(1)) / (jd(w.group(2)) - jd(w.group(1))):.2e}"
        ml = re.search(r'm at d_last ([\d.-]+)', notes)
        try: dur = jd(r['date_last']) - jd(r['date_first'])
        except Exception: dur = 0
        if ml and float(ml.group(1)) > 6 and dur > 5:
            flags.append(f'duration-inconsistent (m {ml.group(1)} at last date)')
        if any(k in r['comet'] for k in KREUTZ):
            flags.append('Kreutz-group orientation: equally a fit for any Kreutz sungrazer (R1-A..D, 1843 D1, Ikeya-Seki, Pereyra...)')
        nok, ntot = int(r['n_obs_ok']), int(r['n_obs_total'])
        wf = float(r['window_fraction'] or 1)
        if 'WEAK' in notes: g = 'C'
        elif nok >= 2 and nok == ntot and wf < 1e-3 and float(r['peak_mag']) <= 4 and not any(f.startswith('duration') for f in flags): g = 'A'
        else: g = 'B'
        if g == 'A' and eid in ONE_POS: g = 'B'   # only one positional obs (other obs is sky/visibility only)
        if r['classification'] == 'KNOWN-CONFIRMED' and eid == 'E0989': g = 'A'
    else:
        g = '-'
        if eid in geo: flags.append('geometry-only fits failing m<=4 (M1 mostly default 6): ' + '; '.join(geo[eid]))
    if eid in EVINFO: flags.append(EVINFO[eid])
    r['notes'] = f"grade={g}; " + '; '.join(flags + ([notes] if notes else []))
    out.append(r)
# events left with no rows -> UNMATCHED
seen = {r['event_id'] for r in out}
for r in raw:
    if r['event_id'] not in seen:
        seen.add(r['event_id'])
        r = dict(r, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='0', window_fraction='', peak_mag='',
                 classification='UNMATCHED', literature_ref='', notes='grade=-; all candidate fits dropped as impossible (see log)')
        out.append(r)
out.sort(key=lambda r: (r['event_id'], r['classification'] != 'KNOWN-CONFIRMED', r['notes'][:7], float(r['window_fraction'] or 9)))
cols = list(raw[0].keys())
with open(D + 'match-900-999.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(out)
print('\n'.join(dropped)); print(len(raw), '->', len(out), 'rows')
import collections; print(collections.Counter(r['classification'] for r in out))
print(collections.Counter(r['notes'][:7] for r in out))
