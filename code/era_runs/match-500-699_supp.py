"""match-500-699 supplement (resume run 2026-12-15).
Re-uses match-500-699_scan.py (events + candidate set + scanning loop, unchanged parameters) but
 - rescans E500-08 adding byzantine-015 (539 Dec, in Sagittarius, evening after the Sun; Constantinople)
 - rescans E500-32 adding byzantine-014 (626 March, in the west after sunset; Constantinople)
 - scans new E500-54 = byzantine-008 (602, xiphias, year only; Constantinople) -- Tomita-Gerber-Honda ~602 lead
Writes code/match-500-699_supp.csv and code/match-500-699_supp_runinfo.json; merged by match-500-699_merge.py.
"""
import sys
SRC = open('/mnt/project-files/comets/matches/code/match-500-699_scan.py', encoding='utf-8').read()
head, tail = SRC.split('# ---------------------------------------------------------------- scanning')
g = {'__name__': 'm500supp'}
exec(compile(head, 'match-500-699_scan.py[head]', 'exec'), g)
ob, jd, between, E = g['ob'], g['jd'], g['between'], g['E']
CON = (41.0, 29.0)
old = {e['id']: e for e in E}
new = []
e8 = dict(old['E500-08'])
e8['recs'] += ';byzantine-015;syriac-015;syriac-016'
e8['cult'] += '; Byzantine; Syriac'
e8['obs'] = e8['obs'] + [ob('0539-12-15', CON, ra_range=(240, 290), sky='dusk', date_tol_days=15, date_step=3,
                            label='539-12 in Sagittarius, after the Sun (Procopius)')]
e8['pos'] += '; Byz: Sagittarius, evening (Dec)'
e8['min_ok'] = 2; e8['notes'] = 'min_ok=2 of 3 (Byzantine position by zodiac sign, wide RA box 240-290)'
new.append(e8)
e32 = dict(old['E500-32'])
e32['recs'] += ';byzantine-014'
e32['cult'] += '; Byzantine'
e32['obs'] = e32['obs'] + [ob('0626-03-15', CON, sky='dusk_west', date_tol_days=15, date_step=3, label='626-03 W after sunset (Byz)')]
e32['pos'] += '; Byz: W after sunset (March)'
new.append(e32)
g['E'] = E[:0]
g['ev']('E500-54', 'byzantine-008', '0602', '0602', 'Byzantine (Zonaras; Theophanes AM 6094)',
        [ob('0602-07-01', CON, date_tol_days=182, date_step=6, label='602 xiphias (year only, vis only)')],
        'none (year only)', notes='year precision: very weak; Tomita-Gerber-Honda ~602 lead target')
E[:] = new + g['E']
g['E'] = E
tail = tail.replace("OUTDIR + 'match-500-699.csv'", "CODE + 'match-500-699_supp.csv'").replace("CODE + 'match-500-699_runinfo.json'", "CODE + 'match-500-699_supp_runinfo.json'")
exec(compile(tail, 'match-500-699_scan.py[scan]', 'exec'), g)
