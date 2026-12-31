"""Match records dated 1000-1099 AD against orbits (MATCH_SPEC.md).
Run:  cd /mnt/project-files/comets/orbits/code && python3 /mnt/project-files/comets/matches/code/match-1000-1099_run.py
Needs /tmp/m10/periodic.json from match-1000-1099_periodic.py (N-body passages of 1P,109P,55P,12P).
Writes /mnt/project-files/comets/matches/match-1000-1099.csv and /tmp/m10/details.txt
"""
import sys, os, csv, json, math, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
os.chdir('/mnt/project-files/comets/orbits/code')
import numpy as np
import match, astro, mansions
from match import Observation as _O

OUT = '/mnt/project-files/comets/matches/match-1000-1099.csv'
DET = '/tmp/m10/details.txt'
SLUG = 'match-1000-1099'

# observer sites (lat, lon east)
KAIFENG = dict(lat=34.8, lon=114.3)
LIAO = dict(lat=42.0, lon=118.0)
KAESONG = dict(lat=38.0, lon=126.6)
BAGHDAD = dict(lat=33.3, lon=44.4)
ENGLAND = dict(lat=51.5, lon=-1.0)
ARMENIA = dict(lat=40.5, lon=43.6)
BARI = dict(lat=41.1, lon=16.9)
KYOTO = dict(lat=35.0, lon=135.8)


def O(date, site=KAIFENG, **kw):
    kw.setdefault('lat', site['lat']); kw.setdefault('lon', site['lon'])
    if kw.get('date_tol_days', 0) > 6:
        kw.setdefault('date_step', 2.0)
    return _O(date, **kw)


def jd(s):
    return astro.parse_date(s)


def two_mansions(m1, m2, date):
    j = jd(date)
    lo, _ = mansions.mansion_ra_range(m1, j)
    _, hi = mansions.mansion_ra_range(m2, j)
    return (lo, hi)


# ------------------------------------------------------------------ events
# each: id, record_ids, date_first, date_last, cultures, positions (text), obs list, min_ok,
#       end check (date, site) for duration consistency, kind ('pos'|'vis'|'skip'), note, literature
EVENTS = []


def ev(eid, recs, d0, d1, cultures, positions, obs, min_ok=None, end=None, kind='pos', note='', lit=None):
    EVENTS.append(dict(id=eid, recs=recs, d0=d0, d1=d1, cultures=cultures, positions=positions, obs=obs,
                       min_ok=min_ok, end=end, kind=kind, note=note, lit=lit or {}))


ev('E1000-01', 'west-096', '1002-08-04', '1002-08-04', 'Arabic', 'rose (no position)',
   [O('1002-08-04', BAGHDAD, local_hour=2.0, label='08-04 rose (night)')], kind='vis',
   note='Possibly year-slip duplicate of west-097 (Ramadan 393 = Jul 1003).')
ev('E1000-02', 'west-097', '1003-07-04', '1003-08-02', 'Arabic', 'rose (no position), month Ramadan 393',
   [O('1003-07-18', BAGHDAD, local_hour=2.0, date_tol_days=14, label='Ramadan 393 rose')], kind='vis')
ev('E1000-03', 'cn-song-014;cn-song-015;cn-song-016;armenian-georgian-002', '1003-12-21', '1004-01-23',
   'Chinese;Armenian', '12-21 犯輿鬼; 12-24 井鬼; 五諸侯/五車 (~01-05); 入參 (~01-20); >30 d',
   [O('1003-12-21', mansion='鬼', label='12-21 旄頭犯輿鬼'),
    O('1003-12-24', ra_range=two_mansions('井', '鬼', '1003-12-24'), label='12-24 井鬼'),
    O('1004-01-05', asterism='五車', date_tol_days=8, label='~01-05 歷五諸侯五車'),
    O('1004-01-20', mansion='參', date_tol_days=8, label='~01-20 入參')],
   min_ok=3, end=('1004-01-23', KAIFENG))
ev('E1000-04', 'cn-song-017;cn-song-018;cn-song-019', '1005-10-01', '1005-10-14', 'Chinese',
   '10-01 紫微; 10-04 天棓側; ~10-10 華蓋 (Cas); 11 d',
   [O('1005-10-01', asterism='紫微垣', label='10-01 孛于紫微'),
    O('1005-10-04', asterism='天棓', label='10-04 天棓側'),
    O('1005-10-11', asterism='華蓋', date_tol_days=4, label='~10-11 歷華蓋')],
   min_ok=2, end=('1005-10-14', KAIFENG))
ev('E1000-05', 'cn-song-020;korea-japan-064;korea-japan-065;korea-japan-066;west-098;cn-song-021',
   '1006-04-03', '1006-08-13', 'Chinese;Korean;Japanese;Arabic', '騎官 / 氐南 (Lupus), stationary 3 yr',
   [O('1006-05-06', asterism='騎官', label='05-06 騎官西一度')], kind='pos',
   note='SN 1006 (supernova, stationary for years) - not a comet; scanned only for completeness.',
   lit={'none': 'SN 1006'})
ev('E1000-06', 'cn-song-022', '1011-02-08', '1011-02-08', 'Chinese', '南斗魁前',
   [O('1011-02-08', asterism='南斗', label='02-08 南斗魁前')])
ev('E1000-07', 'cn-song-023;cn-song-024;cn-song-025;korea-japan-067;korea-japan-068', '1014-02-12', '1014-03-07',
   'Chinese (Liao, Song);Korean', '02-12 evening W (Liao); 02-27 五車; 03-07 入大陵',
   [O('1014-02-12', LIAO, sky='dusk_west', label='02-12 夕見西方'),
    O('1014-02-27', KAESONG, asterism='五車', label='02-27 at 五車'),
    O('1014-03-07', KAESONG, asterism='大陵', label='03-07 入大陵')], min_ok=2)
ev('E1000-08', 'west-099', '1015-02', '1015-02', 'Latin (Bari)', 'no position',
   [O('1015-02-15', BARI, date_tol_days=14, label='Feb 1015 cometa')], kind='vis',
   note='Bari year may run from 1 Sept; could also be the Feb 1014 comet (E1000-07) with a year error.')
ev('E1000-09', 'cn-song-026', '1014-09-29', '1014-09-29', 'Chinese', 'no position (Hanyu star re-appeared, short tail)',
   [O('1014-09-29', label='09-29 含譽星再見')], kind='vis')
ev('E1000-10', 'korea-japan-069;cn-song-027;cn-song-028;cn-song-029;cn-song-030', '1018-08-03', '1018-09-09',
   'Chinese;Korean', '08-04 NE of β UMa; 天牢; 文昌; 紫微; 三台; 軒轅; 09-09 七星; 37 d',
   [O('1018-08-04', ra=168.0, dec=60.0, radius=6.0, frame='j2000', label='08-04 北斗魁第二星東北'),
    O('1018-08-09', asterism='天牢', date_tol_days=4, label='~08-09 歷天牢'),
    O('1018-08-13', asterism='文昌', date_tol_days=5, label='~08-13 掃文昌'),
    O('1018-08-20', asterism='三台', date_tol_days=6, label='~08-20 三台'),
    O('1018-08-28', asterism='軒轅', date_tol_days=8, label='~08-28 軒轅'),
    O('1018-09-08', mansion='星', date_tol_days=2, label='09-08 至七星')],
   min_ok=4, end=('1018-09-09', KAIFENG))
ev('E1000-11', 'korea-japan-070', '1019-02-06', '1019-02-06', 'Korean', '宗正 宗人 市樓 (Tianshi, Oph)',
   [O('1019-02-06', KAESONG, ra=265.0, dec=0.0, radius=10.0, frame='j2000', label='02-06 宗正宗人市樓')],
   note='Possibly duplicate of E1000-12 (same text, 12/29 of different years).')
ev('E1000-12', 'korea-japan-071', '1020-01-26', '1020-01-26', 'Korean', '宗正 宗人 市樓 (Tianshi, Oph)',
   [O('1020-01-26', KAESONG, ra=265.0, dec=0.0, radius=10.0, frame='j2000', label='01-26 宗正宗人市樓')])
ev('E1000-13', 'cn-song-031;cn-song-032', '1021-05-25', '1021-08-08', 'Chinese',
   '05-25 NW of 軒轅 front star; past Regulus; 太微 occults 右執法 (β Vir) ~06-10; 75 d',
   [O('1021-05-25', asterism='軒轅', label='05-25 軒轅前星西北'),
    O('1021-06-08', ra=177.7, dec=1.8, radius=4.0, frame='j2000', date_tol_days=12, label='~06-08 掩右執法')],
   min_ok=2, end=('1021-08-08', KAIFENG))
ev('E1000-14', 'cn-song-033;cn-song-034', '1032-07-15', '1032-07-27', 'Chinese', 'NE near horizon (dawn), like Jupiter, 13 d',
   [O('1032-07-15', sky='dawn_east', label='07-15 東北方近濁'),
    O('1032-07-27', sky='dawn_east', mag_limit=5.0, label='07-27 last')], kind='vis',
   lit={'C/1743 X1': 'Meyer & Kronk 2025 list 1032 among candidate returns of C/1743 X1 (not in orbit set)'})
ev('E1000-15', 'cn-song-035', '1033-03-05', '1033-03-05', 'Chinese', 'NE (dawn), Hanyu star, rays 2 chi',
   [O('1033-03-05', sky='dawn_east', label='03-05 東北方')], kind='vis')
ev('E1000-16', 'cn-song-036;cn-song-037;cn-song-038;korea-japan-072', '1034-09-20', '1034-10-22',
   'Chinese;Korean', '09-20 張翼 (above); Korea 軫→翼張 vapour; 12 or 33 d',
   [O('1034-09-20', ra_range=two_mansions('張', '翼', '1034-09-20'), label='09-20 孛于張翼')],
   end=('1034-10-01', KAIFENG))
ev('E1000-17', 'cn-song-039', '1035-01-15', '1035-01-15', 'Chinese', '外屏 (Psc)',
   [O('1035-01-15', ra=15.0, dec=7.0, radius=8.0, frame='j2000', label='01-15 出外屏')])
ev('E1000-18', 'korea-japan-073', '1037-03-19', '1037-03-19', 'Korean', '"five comets" (atmospheric)', [],
   kind='skip', note='Five simultaneous "comets" 5-6 chi: atmospheric/auroral; not scanned.')
ev('E1000-19', 'armenian-georgian-003', '1040', '1041', 'Armenian', 'evening W, reached Pleiades and Moon, retrograde',
   [O('1040-04-01', ARMENIA, ra=56.75, dec=24.1, radius=7.0, frame='j2000', sky='dusk_west',
      date_tol_days=60, date_step=2.0, label='AE489 spring: Pleiades, evening W')], kind='pos',
   note='AE 489 = Mar 1040 - Mar 1041; Pleiades in evening west constrains to ~Feb-May; scanned 1040-02..06 '
        '(a second variant Jan-Mar 1041 is in details).')
ev('E1000-20', 'korea-japan-074;cn-song-040;korea-japan-075', '1041-09-01', '1041-12-01', 'Chinese;Korean',
   '09-01 white vapour in 星, S of α Hya, dawn E, toward 天相; Korea 8th & 10th lunar month in E; 90+ d',
   [O('1041-09-01', mansion='星', ra=142.0, dec=-14.0, radius=8.0, frame='j2000', sky='dawn_east',
      label='09-01 星宿大星南 dawn E'),
    O('1041-09-05', KAESONG, sky='dawn_east', date_tol_days=14, label='Korea 8th month, E'),
    O('1041-11-03', KAESONG, sky='dawn_east', date_tol_days=14, label='Korea 10th month, E')],
   min_ok=2, end=('1041-11-30', KAIFENG),
   lit={'C/1963 R1 (Pereyra)': 'Hasegawa & Nakano 2001 / Sekanina 2025: proposed 1041 (Aug 4 +-4)'})
ev('E1000-21', 'cn-song-041;cn-song-042', '1049-03-10', '1049-07-01', 'Chinese',
   '03-10 虛 dawn E, tail SW; passed 紫微; reached 婁; 114 d',
   [O('1049-03-10', mansion='虛', sky='dawn_east', label='03-10 出虛 晨見東方'),
    O('1049-04-15', asterism='紫微垣', date_tol_days=25, label='~04 歷紫微'),
    O('1049-06-20', mansion='婁', date_tol_days=12, label='~06-20 至婁')],
   min_ok=2, end=('1049-07-01', KAIFENG))
ev('E1000-22', 'west-100', '1051-06-20', '1051-06-20', 'Arabic', 'daytime, fell (bolide)', [], kind='skip',
   note='Daytime object that "fell" while watched: fireball, not a comet; not scanned.')
ev('E1000-23', 'korea-japan-076', '1053-02-25', '1053-03-05', 'Korean', '02-25 from 庫樓 into 翼',
   [O('1053-02-25', KAESONG, asterism='庫樓', label='02-25 出庫樓'),
    O('1053-03-04', KAESONG, mansion='翼', date_tol_days=6, label='~03-04 入翼')], min_ok=2)
ev('E1000-24', 'cn-song-043', '1053', '1053', 'Chinese', '昴 (anecdotal; year only)',
   [O('1053-07-01', mansion='昴', date_tol_days=180, date_step=4.0, label='1053 客星出昴')], kind='pos',
   note='Anecdote; may be a garbled reference to SN 1054.')
ev('E1000-25', 'korea-japan-077;cn-song-044;cn-song-045;cn-song-046', '1054-07-04', '1056-04-06',
   'Chinese;Japanese', '天關 SE a few cun, stationary 643 d',
   [O('1054-07-04', asterism='天關', sky='dawn_east', label='07-04 天關東南')],
   note='SN 1054 (Crab) - not a comet; scanned only for completeness.')
ev('E1000-26', 'cn-song-047;cn-song-048;west-101', '1056-07-21', '1056-09-28', 'Chinese;Arabic',
   'lunar 7th month 紫微 → 七星, in E (morning), white >1 zhang; Baghdad pre-dawn ~08-26..09-28; ends 09-25',
   [O('1056-08-04', asterism='紫微垣', date_tol_days=14, label='7th month 出紫微'),
    O('1056-08-26', BAGHDAD, sky='dawn', date_tol_days=4, label='08-26 Baghdad pre-dawn'),
    O('1056-09-10', mansion='星', sky='dawn_east', date_tol_days=14, label='~09 孛于七星 (E)')],
   min_ok=2, end=('1056-09-25', KAIFENG))
ev('E1000-27', 'cn-song-049', '1061-08', '1061-09', 'Chinese', '心 (Sco), autumn (memorial)',
   [O('1061-09-01', mansion='心', date_tol_days=30, label='autumn 1061 彗纏心')])
ev('E1000-28', 'korea-japan-078', '1063-06-08', '1063-06-08', 'Korean', '大角 (Arcturus), tail to 杵',
   [O('1063-06-08', KAESONG, asterism='大角', label='06-08 出大角')])
ev('E1000-29', 'korea-japan-079', '1063-08-22', '1063-08-22', 'Korean', 'from the north, tail toward 杵',
   [O('1063-08-22', KAESONG, dec_range=(35.0, 90.0), label='08-22 出北方')])
ev('E1000-30', 'korea-japan-080', '1065-08-01', '1065-08-01', 'Korean', 'no position (guest star like a lamp)',
   [O('1065-08-01', KAESONG, label='08-01 客星')], kind='vis',
   note='41 d before Liao 天廟 guest star (E1000-31); could be the same object.')
ev('E1000-31', 'cn-song-050', '1065-09-11', '1065-09-11', 'Chinese (Liao)', '犯天廟 (Pyx/Ant)',
   [O('1065-09-11', LIAO, ra=145.0, dec=-28.0, radius=10.0, frame='j2000', label='09-11 犯天廟')])
ev('E1000-32', 'west-102;west-103;armenian-georgian-004;cn-song-051;cn-song-052;cn-song-053;korea-japan-081;west-104;cn-song-054',
   '1066-04-02', '1066-06-07', 'Chinese;Korean;Arabic;Armenian;Latin;Old English',
   '04-02 室/壁 dawn E; 04-24 昴 dusk W; 04-25 畢; 06-07 張 (CALIBRATION)',
   [O('1066-04-02', mansion='室', sky='dawn_east', label='04-02 營室 dawn E'),
    O('1066-04-24', mansion='昴', sky='dusk_west', label='04-24 昏見于昴'),
    O('1066-04-25', mansion='畢', sky='dusk', label='04-25 孛于畢'),
    O('1066-04-24', ENGLAND, sky='dusk_west', label='04-24 England evening'),
    O('1066-06-07', mansion='張', date_tol_days=2, mag_limit=6.0, label='06-07 至張而沒')],
   min_ok=4, end=('1066-06-07', KAIFENG),
   lit={'1P/Halley': 'Yeomans & Kiang 1981; T 1066-03-20.9 (established)'})
ev('E1000-33', 'cn-song-055', '1069-07-12', '1069-07-23', 'Chinese', '箕度中 → 犯箕; 12 d',
   [O('1069-07-12', mansion='箕', label='07-12 出箕度中'),
    O('1069-07-23', mansion='箕', label='07-23 犯箕')], min_ok=2)
ev('E1000-34', 'cn-song-056;cn-song-057;armenian-georgian-005', '1070-12-25', '1070-12-25', 'Chinese;Armenian',
   '天囷 (Treatise) / 婁 (Veritable Records)',
   [O('1070-12-25', asterism='天囷', label='12-25 出天囷'),
    O('1070-12-25', mansion='婁', label='12-25 出婁')], min_ok=1)
ev('E1000-35', 'korea-japan-082', '1073-09-10', '1073-09-10', 'Korean', 'S of 東壁',
   [O('1073-09-10', KAESONG, mansion='壁', dec_range=(-35.0, 15.0), label='09-10 東壁南')],
   note='Recurs at same place 1074-08 (E1000-37): nova candidate (Yang et al. 2005, R Aqr proposed).')
ev('E1000-36', 'korea-japan-083', '1074-03-17', '1074-03-17', 'Korean', 'lunar halo like a comet', [], kind='skip',
   note='Lunar halo/pillar - atmospheric; not scanned.')
ev('E1000-37', 'korea-japan-084', '1074-08-19', '1074-08-19', 'Korean', 'S of 東壁',
   [O('1074-08-19', KAESONG, mansion='壁', dec_range=(-35.0, 15.0), label='08-19 東壁南')],
   note='Same place as 1073-09 (E1000-35): nova candidate.')
ev('E1000-38', 'cn-song-058;cn-song-059;korea-japan-085', '1075-11-17', '1075-11-29', 'Chinese;Korean',
   '11-17 軫 in SE (dawn), like Saturn; tail to NW growing 3-7 chi; 12 d',
   [O('1075-11-17', mansion='軫', sky='dawn_east', label='11-17 軫度中 SE'),
    O('1075-11-18', KAESONG, mansion='軫', label='11-18 Korea 軫'),
    O('1075-11-20', mansion='軫', date_tol_days=1, label='11-20 指左轄 (still near 軫)')],
   min_ok=2, end=('1075-11-29', KAIFENG))
ev('E1000-39', 'cn-song-060', '1080-01-06', '1080-01-06', 'Chinese (Liao)', '犯尾 (Sco)',
   [O('1080-01-06', LIAO, mansion='尾', label='01-06 彗犯尾')])
ev('E1000-40', 'cn-song-061;cn-song-062', '1080-08-10', '1080-09-14', 'Chinese',
   '08-10 NW evening 軫 S of 郎位; 08-13 翼; 08-15 crossing 郎位; 08-27 dawn 張; 08-30 犯軒轅; end 09-14',
   [O('1080-08-10', mansion='軫', sky='dusk_west', label='08-10 西北 軫度中'),
    O('1080-08-13', mansion='翼', label='08-13 翼度中'),
    O('1080-08-15', asterism='郎位', label='08-15 斜穿郎位'),
    O('1080-08-27', mansion='張', sky='dawn_east', label='08-27 晨出張度中'),
    O('1080-08-30', asterism='軒轅', label='08-30 犯軒轅')],
   min_ok=3, end=('1080-09-14', KAIFENG))
ev('E1000-41', 'cn-song-063;cn-song-064', '1092-01-08', '1092-05-07', 'Chinese',
   '01-08 參度中 掩廁 (Lep); 01-09 九斿 (Eri); 01-30 入奎; dispersed in 奎 05-07; 121 d',
   [O('1092-01-08', mansion='參', ra=83.0, dec=-19.0, radius=7.0, frame='j2000', label='01-08 參 掩廁'),
    O('1092-01-09', asterism='九斿', label='01-09 犯九斿'),
    O('1092-01-30', mansion='奎', date_tol_days=1, label='12th-month guiyou 入奎')],
   min_ok=2, end=('1092-05-07', KAIFENG))
ev('E1000-42', 'korea-japan-086', '1094-02-07', '1094-02-07', 'Korean', '"comets" beside the sun (halo)', [], kind='skip',
   note='Parhelia/halo phenomenon; not scanned.')
ev('E1000-43', 'korea-japan-087', '1095-02-08', '1095-02-08', 'Korean', '"comets" on both sides of sun (halo)', [],
   kind='skip', note='Halo phenomenon; not scanned.')
ev('E1000-44', 'west-105', '1097-07-14', '1097-08-12', 'Arabic', 'no position, Sha\'ban 490, 20 d',
   [O('1097-07-28', BAGHDAD, date_tol_days=14, label="Sha'ban 490")], kind='vis',
   note='Two months before the Oct 1097 comet; maybe a month error for the same comet.')
ev('E1000-45', 'west-106;armenian-georgian-006;cn-song-065;korea-japan-088;west-107;cn-song-066;cn-song-067',
   '1097-10-02', '1097-10-25', 'Chinese (Liao, Song);Korean;Old English;Latin;Armenian',
   '10-02 W evening (Liao); 10-04 SW evening (England), between 杵 and 房 (Korea); 10-06 氐; 10-09 入天市; '
   '10-16 犯宦者; 10-17 犯帝座; 10-25 gone',
   [O('1097-10-02', LIAO, sky='dusk_west', label='10-02 Liao 西方'),
    O('1097-10-04', ENGLAND, sky='dusk_west', label='10-04 England SW evening'),
    O('1097-10-06', mansion='氐', label='10-06 氐度中'),
    O('1097-10-09', asterism='天市垣', label='10-09 入天市垣'),
    O('1097-10-16', ra=252.0, dec=17.0, radius=6.0, frame='j2000', label='10-16 犯宦者'),
    O('1097-10-17', asterism='帝座', label='10-17 犯帝座')],
   min_ok=5, end=('1097-10-25', KAIFENG))

# ------------------------------------------------------------------ candidate comets
def ystr_to_jd(s):
    s = s.strip()
    try:
        return astro.parse_date(s.lstrip('+'))
    except Exception:
        return None


def load_returns():
    rows = []
    for r in csv.DictReader(open('/mnt/project-files/comets/orbits/predicted_returns.csv', encoding='utf-8')):
        if r['T_nbody'].startswith('before'):
            continue
        lo, hi = ystr_to_jd(r['win_3sig_lo']), ystr_to_jd(r['win_3sig_hi'])
        if lo is None or hi is None or not r['T_nbody_jd'] or not r['nbody_q']:
            continue
        rows.append(dict(name=r['name'], n=int(r['n_back']), lo=lo, hi=hi, Tn=float(r['T_nbody_jd']),
                         q=float(r['nbody_q']), i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']),
                         P=float(r['nbody_P_osc_y']) if r['nbody_P_osc_y'] else float(r['per_y']),
                         M1src=r['M1_source']))
    # periodic comets: N-body passages (this slug's own integration), window = T +- max(1 yr, 0.5% of n*P)
    per = json.load(open('/tmp/m10/periodic.json'))
    for name, ps in per.items():
        c = match.load_comet(name)
        for k, p in enumerate(ps, start=1):
            age_y = (c['tp'] - p['T']) / 365.25
            half = max(1.0, 0.005 * age_y) * 365.25 + 30
            rows.append(dict(name=name, n=k, lo=p['T'] - half, hi=p['T'] + half, Tn=p['T'], q=p['q'], i=p['i'],
                             om=p['om'], w=p['w'], P=p['P_osc_yr'], M1src='periodic', e_direct=p['e']))
    return rows


ELEM = {r['name']: r for r in match.load_elements()}


def comet_obj(ret):
    c = match.load_comet(ret['name'])
    c = dict(c)
    if 'e_direct' in ret:
        e = ret['e_direct']
    else:
        a = ret['P'] ** (2.0 / 3.0) if ret['P'] and ret['P'] > 0 else None
        e = 1 - ret['q'] / a if a else c['e']
        if not (0 < e < 1):
            e = c['e']
    c.update(q=ret['q'], e=e, i=ret['i'], om=ret['om'], w=ret['w'])
    return c


def event_span(e):
    d = [o.jd_ut() for o in e['obs']]
    tol = max([o.date_tol_days for o in e['obs']] + [0])
    return min(d) - tol, max(d) + tol


def run_event(e, rets, fh):
    res_rows = []
    if e['kind'] == 'skip' or not e['obs']:
        return res_rows
    a, b = event_span(e)
    n = len(e['obs'])
    min_ok = e['min_ok'] or n
    for ret in rets:
        lo = max(ret['lo'], a - 400)
        hi = min(ret['hi'], b + 400)
        if hi <= lo:
            continue
        c = comet_obj(ret)
        # coarse 2-d scan, geometry + elongation; magnitude relaxed to 99 (soft filter applied later)
        obs = e['obs']
        obs_geo = [_O(**{**o.__dict__, 'mag_limit': 99.0}) for o in obs]
        r0 = match.scan(c, obs_geo, lo, hi, step=2.0, min_ok=max(1, min_ok - 1))
        if not r0['solutions'] and r0['n_solutions'] == 0:
            continue
        # refine 0.25 d around coarse hits
        T = r0['T'][r0['mask']]
        grid = np.unique(np.concatenate([np.arange(t - 6, t + 6.01, 0.25) for t in T]))
        grid = grid[(grid >= lo) & (grid <= hi)]
        r1 = match.scan(c, obs_geo, T_grid=grid, min_ok=min_ok)
        if r1['n_solutions'] == 0:
            continue
        # matched T measure (days) = n_ok-points * 0.25
        ok_days = r1['mask'].sum() * 0.25
        # strict magnitude (as given) solutions
        r2 = match.scan(c, obs, T_grid=grid, min_ok=min_ok)
        ok_days_mag = r2['mask'].sum() * 0.25
        sols = r1['solutions']
        best = sols[0]
        # peak brightness over the observations at best T
        kb = int(np.argmin(np.abs(r1['T'] - best['T_best'])))
        mags = [p['mag'][kb] for p in r1['per_obs']]
        peak = float(np.min(mags))
        # brightest magnitude achievable among matching T
        mask_idx = np.flatnonzero(r1['mask'])
        allm = np.min(np.array([p['mag'] for p in r1['per_obs']])[:, mask_idx], axis=0)
        brightest = float(np.min(allm))
        T_bright = float(r1['T'][mask_idx[int(np.argmin(allm))]])
        endmag = endel = None
        if e['end']:
            de, site = e['end']
            oe = _O(de, lat=site['lat'], lon=site['lon'], mag_limit=99)
            ee = match.evaluate_obs(c, oe, np.array([best['T_best']]))
            endmag, endel = float(ee['mag'][0]), float(ee['elong'][0])
        win_days = ret['hi'] - ret['lo']
        frac = ok_days / win_days
        Tr = f"{astro.fmt_jd(r1['T'][mask_idx[0]], True)}..{astro.fmt_jd(r1['T'][mask_idx[-1]], True)}"
        fh.write(f"\n### {e['id']} x {ret['name']} n={ret['n']}  window {astro.fmt_jd(ret['lo'])}..{astro.fmt_jd(ret['hi'])} "
                 f"(scanned {astro.fmt_jd(lo)}..{astro.fmt_jd(hi)})\n")
        fh.write(f"geometry-matched T days={ok_days:.2f} (with m<=mag_limit: {ok_days_mag:.2f}); frac of 3sig window={frac:.2e}; "
                 f"peak m at best T={peak:.1f}; brightest m over matching T={brightest:.1f} at {astro.fmt_jd(T_bright, True)}; "
                 f"end-date m={endmag} elong={endel}\n")
        fh.write(match.describe(r1, top=3) + "\n")
        res_rows.append(dict(ret=ret, best=best, n_sol=r1['n_solutions'], ok_days=ok_days, ok_days_mag=ok_days_mag,
                             frac=frac, peak=peak, brightest=brightest, T_bright=T_bright, Trange=Tr,
                             endmag=endmag, endel=endel, sols=sols))
    return res_rows


def main():
    t0 = time.time()
    rets = load_returns()
    only = sys.argv[1:]
    out_rows = []
    with open(DET, 'a' if only else 'w', encoding='utf-8') as fh:
        for e in EVENTS:
            if only and e['id'] not in only:
                continue
            t1 = time.time()
            fh.write(f"\n\n================ {e['id']} {e['d0']}..{e['d1']} [{e['recs']}] {e['positions']}\n")
            rr = run_event(e, rets, fh)
            fh.flush()
            print(e['id'], len(rr), 'fits', f"{time.time() - t1:.0f}s", flush=True)
            out_rows.append((e, rr))
    json.dump([(e['id'], [dict(name=r['ret']['name'], n=r['ret']['n'], T=r['best']['T_best_str'],
                               Trange=r['Trange'], n_ok=r['best']['n_ok'], nobs=len(e['obs']),
                               failed=r['best']['failed'], ok_days=r['ok_days'], ok_days_mag=r['ok_days_mag'],
                               frac=r['frac'], peak=r['peak'], brightest=r['brightest'],
                               T_bright=astro.fmt_jd(r['T_bright'], True), endmag=r['endmag'], endel=r['endel'],
                               win_lo=astro.fmt_jd(r['ret']['lo']), win_hi=astro.fmt_jd(r['ret']['hi']),
                               n_sol=r['n_sol'], M1src=r['ret']['M1src'])
                          for r in rr]) for e, rr in out_rows],
              open('/tmp/m10/fits%s.json' % ('_' + '_'.join(only) if only else ''), 'w'), ensure_ascii=False, indent=1)
    print('total', f"{time.time() - t0:.0f}s")


if __name__ == '__main__':
    main()
