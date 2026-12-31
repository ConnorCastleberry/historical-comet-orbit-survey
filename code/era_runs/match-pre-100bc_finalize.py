"""Classify and write matches/match-pre-100bc.csv from the scan outputs
   code/match-pre-100bc_raw.json (predicted_returns.csv + periodic N-body passages; first run)
   code/match-pre-100bc_historic_raw.json (predicted_returns_historic.csv; resume run).
No orbit computation here except candidate-window bookkeeping. Run: python3 -I match-pre-100bc_finalize.py
Strength (in notes): strong = >=2 positional constraints satisfied, window_fraction<0.01, peak<=3, >=20 vis-days;
moderate = >=1 positional constraint (asterism/mansion/RA-Dec box) satisfied, peak<=3.5, >=10 vis-days;
weak = only date/direction (dawn E / dusk W / north) or none.  Rows with vis_days<5 are dropped (too faint/brief).
"""
import sys, os, csv, json, importlib.util
CODE = '/mnt/project-files/comets/matches/code/'
spec = importlib.util.spec_from_file_location('runmod', CODE + 'match-pre-100bc_run.py')
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
raw = json.load(open(CODE + 'match-pre-100bc_raw.json'))
hist = json.load(open(CODE + 'match-pre-100bc_historic_raw.json')) if os.path.exists(CODE + 'match-pre-100bc_historic_raw.json') else {}
VN = {'E26': 'vietnam-001', 'E30': 'vietnam-002', 'E31': 'vietnam-003', 'E33': 'vietnam-004', 'E34': 'vietnam-005',
      'E39': 'vietnam-006', 'E41': 'vietnam-007', 'E45': 'vietnam-008', 'E49': 'vietnam-009;vietnam-010'}
LITSTAT = {'E01': 'disputed', 'E03': 'disputed', 'E12': 'proposed', 'E15': 'proposed', 'E23': 'established', 'E28': 'established'}
EXTRA_NOTE = {
 'E01': 'Halley windows are centred on -1057 (+-2 yr); the record carries the placeholder year -1045 (Zhou conquest date uncertain: 1046/1045/1057 BC). Zhang (1978) dated the conquest FROM Halley, so the link is circular; orbit test not discriminating.',
 'E03': 'Halley scanned over T in the overlap of -615..-611 with the event span: never enters Beidou with m<4 in summer -612. Agrees with the modern consensus that the 613 BC comet is not Halley.',
 'E12': 'Single loose constraint (evening/west, year only); Halley fits over 47% of its window: consistent, not diagnostic.',
 'E15': 'Kreutz progenitor X/-371 (Sekanina & Chodas 2007) has no orbit/return window in our set; none of the scanned returns (incl. C/1882 R1 and C/1843 D1 fragments) satisfies dusk-W in Dec -372 plus Orion belt in Jan-Feb -371.',
 'E23': 'Halley satisfies all three (E dawn -> N -> W dusk) with T_best 13 d from Yeomans & Kiang -239-05-25.',
 'E28': 'Halley satisfies Pleiades (Oct) + path of Ea (Nov) with T_best equal to the literature T.',
 'E36': 'Exact-day position (觜觿, NW dusk, -146-05-13): no scanned orbit fits. Possibly an uncatalogued comet.',
 'E38': 'Exact-day daily track 房->心->尾->箕 (-146-08-06..11, ~8 deg/day): no scanned orbit fits >=3 of 4 days. Fast close-approach comet, uncatalogued.',
 'E40': '5-station track 柳張->太微->紫宮->天紀->織女 (-137 Apr-Jun): no scanned orbit fits >=4. Probably an uncatalogued comet with unknown orbit.',
}
def npos(obs):
    return sum(1 for o in obs if any(k in o for k in ('asterism', 'mansion', 'ra', 'ra_range')))
def ndir(obs):
    return sum(1 for o in obs if any(k in o for k in ('sky', 'dec_range')))
FIELDS = R.FIELDS
cands = R.load_candidates()
out = []; summary = []
for ev in R.EVENTS:
    if ev['id'] == 'CAL86':
        continue   # calibration outside era (Halley -86): handled in match-100bc-99 (E01)
    obs = (ev.get('variants') or [ev['obs']])[0]
    npo, ndi = npos(obs), ndir(obs)
    recs = ev['recs'] + (';' + VN[ev['id']] if ev['id'] in VN else '')
    cult = ev['cult'] + (';Vietnamese (Toan thu, derivative of Han shu)' if ev['id'] in VN else '')
    base = dict(event_id=ev['id'], record_ids=recs, date_first=ev['d0'], date_last=ev['d1'], cultures=cult, positions_used=ev['pos'])
    lit = ev.get('lit')
    rows = [r for r in raw.get(ev['id'], []) + hist.get(ev['id'], []) if r['vis_days'] >= 5]
    dropped = len(raw.get(ev['id'], []) + hist.get(ev['id'], [])) - len(rows)
    rows.sort(key=lambda r: (-r['n_obs_ok'], r['window_fraction'], r['peak_mag']))
    fitted = set()
    for r in rows:
        nm = r['comet']; fitted.add(nm)
        islit = lit and (nm == lit[0])
        if npo >= 2 and r['n_obs_ok'] >= 2 and r['window_fraction'] < 0.01 and r['peak_mag'] <= 3 and r['vis_days'] >= 20:
            st = 'strong'
        elif npo >= 1 and r['peak_mag'] <= 3.5 and r['vis_days'] >= 10:
            st = 'moderate'
        else:
            st = 'weak'
        if ev['id'] in ('E23', 'E28') and not islit:
            st = 'weak (event already identified with 1P/Halley)'
        notes = [f"strength={st}", f"constraints: {npo} positional, {ndi} direction/twilight", f"vis_days(m<=4,elong>=15)={r['vis_days']}",
                 f"naked_eye={r['naked']}", f"orient={r['orient']}", f"T_nbody_nominal={r['Tn']}"]
        if r.get('failed'): notes.append('failed: ' + r['failed'])
        notes.append('pos@T_best: ' + r['posdesc'])
        if r['peak_mag'] < -6: notes.append('sungrazing geometry, brightness unrealistic')
        if islit and ev['id'] in EXTRA_NOTE: notes.append(EXTRA_NOTE[ev['id']])
        out.append(dict(base, comet=nm, return_n=r['return_n'], T_best=r['T_best'], T_range_fit=r['T_range_fit'],
                        n_obs_ok=r['n_obs_ok'], n_obs_total=r['n_obs_total'], window_fraction=r['window_fraction'],
                        peak_mag=r['peak_mag'], classification='KNOWN-CONFIRMED' if islit else 'NEW-CANDIDATE',
                        literature_ref=(f"{lit[2]} [{LITSTAT.get(ev['id'],'')}; lit T {lit[1]}]" if islit else ''), notes='; '.join(notes)))
    if lit and lit[0] not in fitted:
        inset = any(c['name'] == lit[0] for c in cands)
        out.append(dict(base, comet=lit[0], return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=len(obs),
                        window_fraction='', peak_mag='', classification='KNOWN-CONTRADICTED' if inset else 'UNMATCHED',
                        literature_ref=f"{lit[2]} [{LITSTAT.get(ev['id'],'')}; lit T {lit[1]}]",
                        notes=('literature comet in our set, no fit. ' if inset else 'literature comet not in orbits set. ') + EXTRA_NOTE.get(ev['id'], '')))
    if not rows:
        out.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=len(obs), window_fraction='',
                        peak_mag='', classification='UNMATCHED', literature_ref='',
                        notes='no comet in orbits set fits (predicted_returns + historic + 1P/109P/12P/55P). ' + EXTRA_NOTE.get(ev['id'], '')))
    summary.append((ev['id'], ev['d0'], npo, len(rows), dropped))
# no-scan event: vietnam-011 (bolide)
out.append(dict(event_id='E53', record_ids='vietnam-011', date_first='-139-04', date_last='-139-05', cultures='Vietnamese (Toan thu, from Han shu 6)',
                positions_used='none (有星如日夜出 star like the Sun appeared at night)', comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0,
                n_obs_total=0, window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref='',
                notes='not scanned: almost certainly a bolide/fireball, not a comet (record confidence low)'))
with open('/mnt/project-files/comets/matches/match-pre-100bc.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=FIELDS); w.writeheader(); w.writerows(out)
for s in summary: print(*s)
from collections import Counter
print(Counter(r['classification'] for r in out), len(out))
print(Counter(r['notes'].split(';')[0] for r in out))
