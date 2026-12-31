# match-1100-1199: match 1100-1199 AD comet records against orbits/ (see MATCH_SPEC.md)
# Usage: cd orbits/code; python3 /mnt/project-files/comets/matches/code/match-1100-1199_run.py
import sys, csv, json, time, math
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np
import match, astro
from match import Observation as O

ORB = '/mnt/project-files/comets/orbits/'
OUT = '/mnt/project-files/comets/matches/match-1100-1199.csv'
LOG = []

# observer sites
KAIFENG = dict(lat=34.8, lon=114.3)     # Northern Song capital (to 1127)
HANGZHOU = dict(lat=30.25, lon=120.2)   # Southern Song (from ~1130)
JIN = dict(lat=45.5, lon=126.9)         # Jin Huining (to 1153)
JIN2 = dict(lat=39.9, lon=116.4)        # Jin Zhongdu (from 1153)
KAESONG = dict(lat=37.97, lon=126.55)   # Goryeo
KYOTO = dict(lat=35.0, lon=135.75)
BAGHDAD = dict(lat=33.3, lon=44.4)
ENGLAND = dict(lat=51.5, lon=-1.0)
ARMENIA = dict(lat=37.2, lon=38.8)      # Edessa
EDESSA_ = ARMENIA
JERUSALEM = dict(lat=31.8, lon=35.2)
THANGLONG = dict(lat=21.03, lon=105.85)  # Dai Viet capital (Hanoi)
# v2 (resume 2026-12-15): added records from records/deep-goryeo.csv and records2/*.csv; E1145 mag limits tuned (see _log.md)

def o(date, label, site, **kw):
    return O(date=date, label=label, **site, **kw)

# ---- events -------------------------------------------------------------
# each: id, records, date_first, date_last, cultures, observations, min_ok, lit (literature ref), note
EV = []
def ev(eid, recs, d1, d2, cult, obs, min_ok=None, lit='', note='', untestable=False):
    EV.append(dict(id=eid, recs=recs, d1=d1, d2=d2, cult=cult, obs=obs, min_ok=min_ok, lit=lit,
                   note=note, untestable=untestable))

ev('E1106', 'west-108;west-109;west-110;korea-japan-089;cn-song-068;cn-song-069;armenian-georgian-007;west-111;deep-goryeo-026;byzantine-011;rus-slavic-011;syriac-006;vietnam-014',
   '1105-12-11', '1106-04-03', 'Arabic;Norman;Crusader;Korean;Chinese;Armenian;Anglo-Saxon;Byzantine;Rus;Syriac;Vietnamese',
   [o('1105-12-25', 'Baghdad dusk W (Rabi II, +-15d)', BAGHDAD, sky='dusk_west', date_tol_days=15, date_step=3),
    o('1106-02-09', 'Korea dusk SW', KAESONG, sky='dusk_west'),
    o('1106-02-10', 'Song 奎 (head; tail to 畢) dusk W', KAIFENG, mansion='奎', sky='dusk_west', ra_slop=8),
    o('1106-02-13', 'Armenia dusk SW', ARMENIA, sky='dusk_west'),
    o('1106-02-16', 'England dusk SW', ENGLAND, sky='dusk_west'),
    o('1106-02-06', 'Dai Viet dusk W (1st month)', THANGLONG, sky='dusk_west', date_tol_days=5, date_step=1)],
   min_ok=5, lit='X/1106 C1 Kreutz: Sekanina & Chodas 2007 / Sekanina 2025 -> C/1843 D1 (proposed); Marsden 1967 -> C/1882 R1 & C/1965 S1 (disputed)')
ev('E1100', 'rus-slavic-010', '1100', '1100', 'Rus', [], untestable=True, note='winter, year only, north; low confidence')
ev('E1107', 'korea-japan-090;deep-goryeo-027', '1107-01-07', '1107-01-07', 'Korean', [], untestable=True, note='no position')
ev('E1106b', 'vietnam-015', '1106-06-04', '1106-06-04', 'Vietnamese', [], untestable=True, note='month only, no position')
ev('E1108', 'west-112;syriac-007', '1108-06-01', '1108-06-15', 'Arabic;Syriac',
   [o('1108-06-01', 'Syriac tail E (comet in W evening, inferred)', EDESSA_, sky='dusk_west', date_tol_days=2, date_step=1),
    o('1108-06-15', 'still visible 15 d', EDESSA_, mag_limit=5.0)],
   note='Michael the Syrian: 1 June, tail like a lance toward the east, 15 days, moved daily; Ibn al-Athir 501 AH year only. Evening-west sky inferred from east-pointing tail')
ev('E1110', 'cn-song-070;cn-song-071;west-113;korea-japan-091..098;west-114;deep-goryeo-028..035', '1110-05-29', '1110-07-19',
   'Chinese;Arabic;Korean;Anglo-Saxon',
   [o('1110-05-29', 'Song 奎/婁 dawn', KAIFENG, mansion='奎', ra_slop=12, sky='dawn_east'),
    o('1110-05-29', 'Baghdad dawn E', BAGHDAD, sky='dawn_east', date_tol_days=2, date_step=1),
    o('1110-05-31', 'Korea into 紫微', KAESONG, asterism='紫微垣'),
    o('1110-06-06', 'Korea 天將軍-閣道', KAESONG, ra=26, dec=50, radius=10, frame='j2000'),
    o('1110-06-08', 'Korea near 策', KAESONG, asterism='策'),
    o('1110-06-09', 'Korea NW of 王良', KAESONG, asterism='王良'),
    o('1110-06-10', 'Korea 華蓋-傳舍', KAESONG, asterism='華蓋', asterism_slop=6),
    o('1110-06-11', 'Korea in 華蓋', KAESONG, asterism='華蓋'),
    o('1110-06-12', 'Korea below 華蓋', KAESONG, asterism='華蓋', asterism_slop=6),
    o('1110-06-14', 'Korea 女御宮 (near pole)', KAESONG, dec_range=(68, 90))],
   min_ok=7, lit='C/1110 K1 -> 273P/Pons-Gambart (Hasegawa & Nakano 1995, proposed); 273P (P~188 yr) is NOT in orbits/elements.csv')
ev('E1113', 'korea-japan-099;deep-goryeo-036', '1113-08-15', '1113-08-15', 'Korean',
   [o('1113-08-15', 'Korea beside 營室', KAESONG, mansion='室', ra_slop=6)])
ev('E1114', 'west-115', '1114-05', '1114-05', 'Anglo-Saxon', [], untestable=True, note='month only, no position')
ev('E1123', 'korea-japan-100;deep-goryeo-037', '1123-08-11', '1123-08-11', 'Korean',
   [o('1123-08-11', 'Korea at 北斗', KAESONG, asterism='北斗')])
ev('E1126a', 'cn-song-072', '1126-07-19', '1126-07-19', 'Chinese',
   [o('1126-07-19', 'Song in 紫微垣', KAIFENG, asterism='紫微垣')])
ev('E1126b', 'cn-song-073;cn-song-074', '1126-12-25', '1127-01-22', 'Chinese',
   [o('1127-01-11', 'Song white vapour from 太微 (comet)', KAIFENG, asterism='太微垣', asterism_slop=10)],
   note='"彗竟天" (across the sky) in intercalary 11th month; head position uncertain (white vapour from Taiwei)')
ev('E1124', 'syriac-017', '1124', '1124', 'Syriac', [], untestable=True, note='year only; long star south-to-north')
ev('E1130', 'korea-japan-101;deep-goryeo-038', '1130-12-30', '1130-12-30', 'Korean',
   [o('1130-12-30', 'Korea between 五車 and 八穀', KAESONG, ra=85, dec=47, radius=12, frame='j2000')],
   note='"vapour like a comet" (medium confidence)')
ev('E1131', 'cn-song-075;cn-song-076', '1131-09', '1131-09', 'Chinese', [], untestable=True, note='month only, no position')
ev('E1132a', 'cn-song-077', '1132-01-05', '1132-01-05', 'Chinese', [], untestable=True, note='no position')
ev('E1132', 'cn-song-078;korea-japan-102;cn-song-079;cn-song-080;korea-japan-103;deep-goryeo-039;deep-goryeo-040', '1132-10-04', '1132-10-27',
   'Chinese (Jin, Song);Korean',
   [o('1132-10-04', 'Jin at 文昌', JIN, asterism='文昌'),
    o('1132-10-05', 'Korea at 八穀', KAESONG, ra=95, dec=52, radius=10, frame='j2000'),
    o('1132-10-07', 'Song in 胃 (4th watch)', HANGZHOU, mansion='胃', local_hour=3.0, date_tol_days=0.25, date_step=0.125),
    o('1132-10-07', 'Korea NW of 攝提? (garbled)', KAESONG, asterism='攝提'),
    o('1132-10-09', 'Song trespass 土司空 (beta Cet)', HANGZHOU, ra=10.9, dec=-18.0, radius=5, frame='j2000', date_tol_days=0.5, date_step=0.125)],
   min_ok=3, lit='C/1132 T1 (no orbit link in literature_known_ids)')
ev('E1138a', 'cn-song-081', '1138-05-11', '1138-06-09', 'Chinese',
   [o('1138-05-25', 'Song 客星 守婁 (5th month, +-15d)', HANGZHOU, mansion='婁', date_tol_days=15, date_step=3)],
   note='guest star, stationary: low comet confidence')
ev('E1138', 'cn-song-082', '1138-09-03', '1138-09-29', 'Chinese',
   [o('1138-09-03', 'Song east (dawn)', HANGZHOU, sky='dawn_east'),
    o('1138-09-20', 'still visible', HANGZHOU, mag_limit=5.0)],
   lit='Kreutz 1138 (Ho 403): Sekanina & Chodas 2007; Sekanina 2025 -> C/1882 R1 & C/1965 S1 parent (proposed)')
ev('E1139', 'cn-song-083', '1139-03-23', '1139-03-23', 'Chinese',
   [o('1139-03-23', 'Song 客星 守亢', HANGZHOU, mansion='亢')], note='guest star, low comet confidence')
ev('E1143', 'armenian-georgian-008', '1143-04-01', '1143-04-08', 'Armenian', [], untestable=True,
   note='"column of light" in north sky, 8 days; possibly aurora')
ev('E1144v', 'vietnam-016', '1144-05-05', '1144-05-05', 'Vietnamese', [], untestable=True, note='4th month, no position; literature (Okazaki) speculates Halley 1145 with VSL year 1 yr early')
ev('E1145', 'west-116;cn-song-084;cn-song-085;cn-song-086;korea-japan-104;korea-japan-105;cn-song-087;deep-goryeo-041;rus-slavic-012',
   '1145-04-05', '1145-07-04', 'Arabic;Chinese (Song, Jin);Korean;Japanese',
   [o('1145-04-05', 'Baghdad dawn E', BAGHDAD, sky='dawn_east', date_tol_days=2, date_step=1, mag_limit=5.0),
    o('1145-04-26', 'Song east (dawn)', HANGZHOU, sky='dawn_east'),
    o('1145-05-14', 'Song again in 參 du (evening)', HANGZHOU, mansion='參', ra_slop=5),
    o('1145-05-14', 'Jin NW evening', JIN, sky='dusk_west'),
    o('1145-05-14', 'Korea NW (qian) dusk', KAESONG, sky='dusk_west'),
    o('1145-06-09', 'Song guest star 守張', HANGZHOU, mansion='張', mag_limit=7.0)],
   min_ok=5, lit='1P/Halley 1145 (T 1145-04-18): Yeomans & Kiang 1981 (established)')
ev('E1146v', 'vietnam-017', '1146-05-13', '1146-05-13', 'Vietnamese', [], untestable=True, note='4th month, no position; literature (Okazaki) speculates Halley 1145 with year offset +1')
ev('E1146', 'west-117', '1146-01', '1146-01', 'Crusader (Jerusalem)', [], untestable=True,
   note='season only, no position; possibly loose reference to Halley 1145')
ev('E1147', 'cn-song-088;cn-song-089;cn-song-090;cn-song-091;cn-song-092', '1146-12-29', '1147-03-05',
   'Chinese (Song, Jin)',
   [o('1146-12-29', 'Song SW in 危 (evening)', HANGZHOU, mansion='危', sky='dusk_west'),
    o('1147-01-06', 'Song SW evening', HANGZHOU, sky='dusk_west'),
    o('1147-02-08', 'Jin east (dawn)', JIN, sky='dawn_east'),
    o('1147-02-12', 'Song NE in 女 (dawn)', HANGZHOU, mansion='女', sky='dawn_east')],
   min_ok=3, note='Dec 1146 SW evening comet and Feb 1147 NE morning comet may be one object through conjunction; also run separately')
ev('E1147a', 'cn-song-088;cn-song-089', '1146-12-29', '1147-01-13', 'Chinese',
   [o('1146-12-29', 'Song SW in 危 (evening)', HANGZHOU, mansion='危', sky='dusk_west'),
    o('1147-01-06', 'Song SW evening', HANGZHOU, sky='dusk_west')])
ev('E1147b', 'cn-song-090;cn-song-091;cn-song-092', '1147-02-08', '1147-03-05', 'Chinese (Song, Jin)',
   [o('1147-02-08', 'Jin east (dawn)', JIN, sky='dawn_east'),
    o('1147-02-12', 'Song NE in 女 (dawn)', HANGZHOU, mansion='女', sky='dawn_east')])
ev('E1156', 'cn-song-093;cn-song-094;cn-song-095;korea-japan-106;korea-japan-107', '1156-07-25', '1156-08-25',
   'Chinese;Korean',
   [o('1156-07-25', 'Song in 東井 (dawn)', HANGZHOU, mansion='井', sky='dawn_east'),
    o('1156-08-01', 'Song trespass 五諸侯', HANGZHOU, asterism='五諸侯', sky='dawn'),
    o('1156-08-14', 'Korea east', KAESONG, sky='dawn_east')],
   min_ok=2)
ev('E1161', 'cn-song-096;cn-song-097', '1161-07-13', '1161-07-22', 'Chinese',
   [o('1161-07-13', 'Song in 角', HANGZHOU, mansion='角'),
    o('1161-07-22', 'Song NE of 天權 (delta UMa)', HANGZHOU, ra=186, dec=60, radius=6, frame='j2000')])
ev('E1163', 'korea-japan-108', '1163-08-10', '1163-08-10', 'Korean', [], untestable=True,
   note='guest star near the Moon; no stellar position')
ev('E1166', 'cn-song-098', '1166-05-01', '1166-05-11', 'Chinese',
   [o('1166-05-06', 'Song guest star W of 五帝坐 (癸酉/癸未)', HANGZHOU, asterism='五帝座', date_tol_days=5, date_step=1)],
   note='guest star, faint, bluish-white')
ev('E1167', 'cn-song-099', '1167', '1167', 'Chinese', [], untestable=True, note='year only; guest star near 軒轅')
ev('E1174', 'vietnam-018', '1174-12-26', '1174-12-26', 'Vietnamese', [], untestable=True, note='12th month, south; no stellar position')
ev('E1175', 'cn-song-100;cn-song-101', '1175-08-10', '1175-08-15', 'Chinese',
   [o('1175-08-10', 'Song above 七公 NW evening', HANGZHOU, asterism='七公', sky='dusk'),
    o('1175-08-14', 'still visible', HANGZHOU, mag_limit=5.0)])
ev('E1181', 'cn-song-102;cn-song-103;korea-japan-109;korea-japan-110;cn-song-104', '1181-08-06', '1182-02-06',
   'Chinese;Japanese',
   [o('1181-08-06', 'Song 客星 傳舍', HANGZHOU, asterism='傳舍'),
    o('1182-01-25', 'Song 客星 still at 傳舍 (185 d)', HANGZHOU, asterism='傳舍')],
   lit='SN 1181 (supernova; 3C 58 / Pa 30) - not a comet')
ev('E1189', 'korea-japan-111', '1189-03-16', '1189-03-16', 'Japanese', [], untestable=True, note='異星, no position')

# ---- candidates -------------------------------------------------------
def jd(s): return astro.parse_date(s if len(s) > 7 else (s + '-15' if len(s) == 7 else s + '-07-01'))
PR = list(csv.DictReader(open(ORB + 'predicted_returns.csv')))
PER = json.load(open('/mnt/project-files/comets/matches/code/match-1100-1199_periodic_passages.json'))
cands = []
for r in PR:
    if r['name'].split('/')[0] in ('1P', '109P', '55P', '12P'):
        continue
    if not r['win_3sig_lo'] or not r['T_nbody_jd'] or r['T_nbody'].startswith('before'):
        continue
    try:
        lo, hi = astro.parse_date(r['win_3sig_lo']), astro.parse_date(r['win_3sig_hi'])
    except Exception:
        continue
    cands.append(dict(name=r['name'], n=int(r['n_back']), lo=lo, hi=hi, Tn=float(r['T_nbody_jd']),
                      naked=r['naked_eye']))
for name, ps in PER.items():
    c = match.load_comet(name)
    for k, p in enumerate(ps):
        T = p['T']
        if not (astro.parse_date('1095-01-01') < T < astro.parse_date('1205-01-01')):
            continue
        n_ = round((c['tp'] - T) / 365.25 / c['per_y'])
        half = 0.005 * n_ * c['per_y'] * 365.25
        cands.append(dict(name=name, n=n_, lo=T - half, hi=T + half, Tn=T, naked='periodic', nb=p))

ccache = {}
def comet_obj(cd):
    key = (cd['name'], cd['n'])
    if key not in ccache:
        c = match.load_comet(cd['name'])
        if 'nb' in cd:
            c = dict(c); c.update(q=cd['nb']['q'], e=cd['nb']['e'], i=cd['nb']['i'], om=cd['nb']['om'], w=cd['nb']['w'])
        else:
            try:
                c = match.comet_for_return(c, cd['Tn'])
            except Exception as ex:
                LOG.append(f"comet_for_return failed {key}: {ex}")
        ccache[key] = c
    return ccache[key]

rows = []
t0 = time.time()
for E in EV:
    d1, d2 = jd(E['d1']), jd(E['d2'])
    base = dict(event_id=E['id'], record_ids=E['recs'], date_first=E['d1'], date_last=E['d2'],
                cultures=E['cult'], positions_used=' | '.join(x.label for x in E['obs']))
    if E['untestable']:
        rows.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', n_obs_total=0,
                         window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref=E['lit'],
                         notes='not testable: ' + E['note']))
        continue
    nobs = len(E['obs'])
    min_ok = E['min_ok'] or nobs
    fits = []
    for cd in cands:
        lo, hi = max(cd['lo'], d1 - 365), min(cd['hi'], d2 + 365)
        if lo >= hi:
            continue
        c = comet_obj(cd)
        res = match.scan(c, E['obs'], lo, hi, step=2.0, min_ok=min_ok)
        if not res['solutions']:
            continue
        # refine each coarse interval at 0.25 d
        fine_days = 0.0; best = None
        for s in res['solutions']:
            r2 = match.scan(c, E['obs'], s['T_start'] - 4, s['T_end'] + 4, step=0.25, min_ok=min_ok)
            fine_days += r2['mask'].sum() * 0.25
            for s2 in r2['solutions']:
                if best is None or (s2['n_ok'], -s2['total_sep']) > (best['n_ok'], -best['total_sep']):
                    best = s2; best_r = r2
        if best is None:
            continue
        ivs = [(s['T_start_str'][:11], s['T_end_str'][:11]) for s in best_r['solutions']]
        win_len = cd['hi'] - cd['lo']
        mags = [ob['mag'] for ob in best['obs']]
        # duration: magnitude at date_last for best T
        od = O(date=d2, **KAIFENG)
        ev_last = match.evaluate_obs(c, od, np.array([best['T_best']]))
        fits.append(dict(base, comet=cd['name'], return_n=cd['n'], T_best=best['T_best_str'],
                         T_range_fit=';'.join(f'{a}..{b}' for a, b in ivs[:4]),
                         n_obs_ok=best['n_ok'], n_obs_total=nobs,
                         window_fraction=round(fine_days / win_len, 5) if win_len > 0 else '',
                         peak_mag=round(min(mags), 1), classification='', literature_ref=E['lit'],
                         notes=(f"naked_eye={cd['naked']}; fit days={fine_days:.1f} of {win_len:.0f}; "
                                f"mag at date_last={float(ev_last['mag'][0]):.1f}; min elong={min(ob['elong'] for ob in best['obs']):.0f}; "
                                f"failed={','.join(best['failed']) or '-'}; "
                                + ' / '.join(f"{ob['label']}:{ob['mansion'][0]}+{ob['mansion'][1]:.0f} m{ob['mag']:.1f}" for ob in best['obs'])),
                         _sep=best['total_sep']))
    LOG.append(f"{E['id']}: {len(fits)} fits, t={time.time()-t0:.0f}s")
    print(LOG[-1], flush=True)
    if not fits:
        rows.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok='', n_obs_total=nobs,
                         window_fraction='', peak_mag='', classification='UNMATCHED', literature_ref=E['lit'],
                         notes='no comet in orbit set fits; ' + E['note']))
    rows.extend(fits)

cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
with open('/mnt/project-files/comets/matches/code/match-1100-1199_raw.json', 'w') as f:
    json.dump(rows, f, default=float)
print('done', time.time() - t0)
