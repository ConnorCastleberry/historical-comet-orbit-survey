"""match-500-699: scan all era events (500-699 AD) against predicted returns + periodic comets.
Run from /mnt/project-files/comets/orbits/code (imports match, mansions, astro)."""
import sys, csv, json, math, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
import numpy as np
import astro, mansions, match
from match import Observation as O

OUTDIR = '/mnt/project-files/comets/matches/'
CODE = OUTDIR + 'code/'
MAGLIM = 4.5
STEP_COARSE, STEP_FINE = 2.0, 0.25

# observer sites (lat, lon)
CHA = (34.3, 108.9); LUO = (34.7, 112.4); JK = (32.05, 118.8); YE = (36.3, 114.3)
JP = (34.7, 135.8); SILLA = (35.8, 129.2); BAEK = (36.5, 127.0)
TOURS = (47.4, 0.7); ITALY = (45.5, 9.5); ENG = (55.0, -1.5); IRL = (54.3, -6.6)

def jd(s): return astro.parse_date(s)

def between(m1, m2, date):
    j = jd(date)
    lo, _ = mansions.mansion_ra_range(m1, j)
    l2, h2 = mansions.mansion_ra_range(m2, j)
    hi = lo + ((h2 - lo) % 360.0)
    return (lo, hi)

def ob(date, site=CHA, **kw):
    lat, lon = site
    kw.setdefault('mag_limit', MAGLIM)
    return O(date, lat=lat, lon=lon, **kw)

# ---------------------------------------------------------------- events
E = []
def ev(eid, recs, d1, d2, cultures, obs, positions, min_ok=None, lit='', notes='', dur=None, noscan=None):
    E.append(dict(id=eid, recs=recs, d1=d1, d2=d2, cult=cultures, obs=obs, pos=positions,
                  min_ok=min_ok, lit=lit, notes=notes, dur=dur, noscan=noscan))

ev('E500-01', 'cn-medieval-102;cn-medieval-103;cn-medieval-104;cn-medieval-105', '0500-12-24', '0501-04-14', 'Chinese (Liang/Qi)',
   [ob('0500-12-24', JK, sky='dusk_west', label='500-12-24 W with Venus (dusk)'),
    ob('0501-02-13', JK, label='501-02-13 spans sky (vis only)')],
   'dusk W 500-12-24; visible 501-02-13', lit='Kreutz suspect list includes 501 (x2) (Hasegawa/England)',
   notes='Kreutz-suspect years; positions too vague')
ev('E500-02', 'cn-medieval-106', '0507-08-15', '0507-08-15', 'Chinese (N.Wei)',
   [ob('0507-08-15', LUO, sky='dawn_east', label='507-08-15 NE dawn')], 'NE at dawn')
ev('E500-03', 'cn-medieval-107;cn-medieval-108;west-057', '0520-10-01', '0520-10-07', 'Chinese (Liang, N.Wei); Ostrogothic Italy',
   [ob('0520-10-01', JK, sky='dawn_east', label='520-10-01 E dawn'), ob('0520-10-07', LUO, sky='dawn_east', label='520-10-07 E')],
   'E at dawn 520-10-01/07', dur=15)
ev('E500-04', 'cn-medieval-109', '0530-08-29', '0530-09-27', 'Chinese (N.Wei)',
   [ob('0530-08-29', LUO, asterism='三台', sky='dawn_east', label='530-08-29 1 zhang E of Zhongtai, dawn NE'),
    ob('0530-09-01', LUO, asterism='三台', sky='dawn', label='530-09-01 NW of Xiatai upper star, dawn'),
    ob('0530-09-04', LUO, sky='dusk_west', label='530-09-04 evening NW'),
    ob('0530-09-15', LUO, mansion='氐', date_tol_days=8, date_step=2, label='530-09 gradually into Di')],
   '三台 (Zhongtai/Xiatai) 08-29/09-01 dawn; dusk W 09-04; into 氐 mid-Sept', min_ok=3,
   lit='1P/Halley 530 (T 530-09-27, Yeomans & Kiang 1981)', dur=29)
ev('E500-05', 'cn-medieval-110', '0533-03-01', '0533-03-01', 'Chinese (Liang)',
   [ob('0533-03-01', JK, label='533-03-01 long star (vis only)')], 'none (visibility only)')
ev('E500-06', 'cn-medieval-111', '0535-07-01', '0535-07-01', 'Chinese (E.Wei)',
   [ob('0535-07-01', YE, asterism='太微', date_tol_days=182, date_step=6, label='535 bo in Taiwei'),
    ob('0535-07-01', YE, ra_range=between('室', '壁', '0535-07-01'), date_tol_days=182, date_step=6, label='535 reached Shi-Bi')],
   'Taiwei -> Xiatai -> Shi/Bi, year-only date (tol +-182 d, order not enforced)', notes='year precision: very weak')
ev('E500-07', 'cn-medieval-112', '0537-02-10', '0537-02-10', 'Chinese (E.Wei)',
   [ob('0537-02-10', YE, asterism='紫宮', date_tol_days=14, date_step=2, label='537-02 guest star in Zigong')], '紫宮 (month)')
ev('E500-08', 'cn-medieval-113', '0539-11-17', '0539-12-01', 'Chinese (Liang, E.Wei)',
   [ob('0539-11-17', JK, mansion='斗', label='539-11-17 Nandou'), ob('0539-12-01', JK, mansion='婁', label='539-12-01 reached Lou')],
   '斗 539-11-17 -> 婁 539-12-01', dur=14)
ev('E500-09', 'cn-medieval-114', '0560-10-09', '0560-10-09', 'Chinese (Chen)',
   [ob('0560-10-09', JK, label='560-10-09 4 chi tail SW (vis only)')], 'none (tail SW)', lit='Kreutz suspect list includes 560')
ev('E500-10', 'cn-medieval-115', '0561-09-26', '0561-09-26', 'Chinese (N.Zhou)',
   [ob('0561-09-26', CHA, mansion='翼', label='561-09-26 guest star in Yi')], '翼')
ev('E500-11', 'cn-medieval-116', '0565-04-21', '0565-04-21', 'Chinese (N.Qi)',
   [ob('0565-04-21', YE, label='565-04 hui (vis only)')], 'none')
ev('E500-12', 'cn-medieval-117;west-058', '0565-07-22', '0565-10-30', 'Chinese (N.Zhou, Chen, N.Qi); Frankish (c.570)',
   [ob('0565-07-22', CHA, asterism='三台', label='565-07-22 at Santai'),
    ob('0565-08-12', CHA, asterism='文昌', date_tol_days=18, date_step=2, label='565-08 entered Wenchang'),
    ob('0565-10-30', CHA, ra_range=between('虛', '危', '0565-10-30'), label='565-10-30 vanished in Xu-Wei')],
   '三台 -> 文昌 -> W wall Zigong -> 危 -> 虛危 (100 d)', min_ok=2, dur=100)
ev('E500-13', 'cn-medieval-118', '0567-07-19', '0567-07-19', 'Chinese (Chen)',
   [ob('0567-07-19', JK, label='567-07-19 hui (vis only)')], 'none')
ev('E500-14', 'cn-medieval-119', '0568-07-20', '0568-08-18', 'Chinese (N.Zhou)',
   [ob('0568-07-20', CHA, mansion='井', label='568-07-20 bo in Dongjing'), ob('0568-08-18', CHA, mansion='鬼', label='568-08-18 8 cun N of Gui')],
   '井 -> 鬼', dur=29)
ev('E500-15', 'cn-medieval-120;cn-medieval-121', '0568-08-27', '0568-11-05', 'Chinese (Chen, N.Zhou, N.Qi)',
   [ob('0568-08-27', JK, ra_range=between('氐', '房', '0568-08-27'), label='568-08-27 E of Di'),
    ob('0568-09-03', CHA, ra_range=between('房', '心', '0568-09-03'), label='568-09-03 Fang-Xin'),
    ob('0568-09-27', CHA, asterism='瓠瓜', label='568-09-27 Hugua'),
    ob('0568-10-16', CHA, mansion='奎', label='568-10-16 entered Kui'),
    ob('0568-11-05', CHA, mansion='婁', label='568-11-05 1 chi N of Lou')],
   '氐/房心 -> 天市 -> 河鼓 -> 瓠瓜 -> 室/離宮 -> 奎 -> 婁 (69 d)', min_ok=4, dur=69)
ev('E500-16', 'cn-medieval-122', '0570-02-11', '0570-02-11', 'Chinese (N.Zhou)', [], '月在氐 halo', noscan='lunar halo phenomenon (record notes); not scanned')
ev('E500-17', 'cn-medieval-123;cn-medieval-124;cn-medieval-125', '0574-04-04', '0574-07-06', 'Chinese (N.Zhou, Chen)',
   [ob('0574-04-04', CHA, asterism='五車', label='574-04-04 3 chi SE of Wuche'),
    ob('0574-05-08', CHA, asterism='文昌', label='574-05-08 entered Wenchang'),
    ob('0574-05-23', CHA, asterism='魁', label='574-05-23 in bowl of Beidou'),
    ob('0574-05-31', CHA, asterism='紫宮', label='574-05-31 bo outside Zigong wall'),
    ob('0574-06-09', CHA, asterism='三台', label='574-06-09 N of Shangtai')],
   '五車 -> 文昌 -> 魁 (guest star, 93 d) + bo 紫宮 -> 上台', min_ok=3, dur=93,
   notes='guest star + bo may be two objects; min_ok=3 of 5')
ev('E500-18', 'cn-medieval-126', '0575-04-27', '0575-04-27', 'Chinese (Chen)',
   [ob('0575-04-27', JK, asterism='大角', label='575-04-27 bo at Dajiao')], '大角')
ev('E500-19', 'korea-japan-034;west-059', '0579-11-15', '0579-11-15', 'Korean (Baekje); Frankish (c.580)',
   [ob('0579-11-15', BAEK, date_tol_days=15, date_step=3, label='579-11 long star 20 d (vis only)')], 'none', dur=20)
ev('E500-20', 'cn-medieval-127;west-060', '0582-01-15', '0582-01-31', 'Chinese (Chen); Frankish (Tours)',
   [ob('0582-01-15', JK, sky='dusk_west', label='582-01-15 SW'),
    ob('0582-01-15', TOURS, sky='dusk_west', date_tol_days=15, date_step=3, label='582-01 W at first hour of night (Tours)')],
   'SW/W evening')
ev('E500-21', 'cn-medieval-128', '0583-02-20', '0583-02-20', 'Chinese (Chen)',
   [ob('0583-02-20', JK, label='583-02-20 pengxing (vis only)')], 'none')
ev('E500-22', 'cn-medieval-129', '0588-11-22', '0588-11-22', 'Chinese (Sui)',
   [ob('0588-11-22', CHA, mansion='牛', label='588-11-22 bo in Qianniu')], '牛')
ev('E500-23', 'cn-medieval-130;korea-japan-035;west-061;west-062', '0595-01-09', '0595-01-31', 'Chinese (Sui); Korean (Baekje); Lombard Italy; Frankish',
   [ob('0595-01-09', CHA, ra_range=between('角', '亢', '0595-01-09'), label='595-01-09 bo at Jiao-Kang')],
   '角亢 (annals; Baekje agrees)', dur=30, notes='treatise variant 虛危/奎婁 scanned as E500-23b')
ev('E500-23b', 'cn-medieval-130', '0595-01-09', '0595-01-09', 'Chinese (Sui treatise variant)',
   [ob('0595-01-09', CHA, ra_range=between('虛', '婁', '0595-01-09'), label='595-01-09 Xu-Wei..Kui-Lou')],
   '虛危 .. 奎婁 (treatise)')
ev('E500-24', 'cn-medieval-131;cn-medieval-132;cn-medieval-133;west-063', '0607-02-28', '0607-06-21', 'Chinese (Sui); Lombard Italy',
   [ob('0607-02-28', CHA, mansion='壁', label='607-02-28 out of Dongbi'),
    ob('0607-03-13', CHA, mansion='奎', label='607-03-13 hui in Kui'),
    ob('0607-04-04', CHA, sky='dusk_west', label='607-04-04 in the west'),
    ob('0607-06-15', CHA, asterism='太微', date_tol_days=10, date_step=2, label='607-06 entered Taiwei')],
   '壁 -> 奎 -> 文昌 -> 大陵 -> 五車 -> 北河 -> 太微', min_ok=3, lit='1P/Halley 607 (T 607-03-15, Yeomans & Kiang 1981)', dur=100)
ev('E500-25', 'cn-medieval-134', '0607-06-25', '0607-06-25', 'Chinese (Sui)',
   [ob('0607-06-25', CHA, asterism='文昌', label='607-06-25 bo at Wenchang Shangjiang')], '文昌')
ev('E500-26', 'cn-medieval-133;west-064', '0607-10-21', '0607-12-15', 'Chinese (Sui); Lombard Italy',
   [ob('0607-10-21', CHA, ra_range=between('角', '亢', '0607-10-21'), label='607-10-21 south, Jiao-Kang/Taiwei'),
    ob('0607-11-30', ITALY, date_tol_days=25, date_step=5, label='607 Nov-Dec comet (vis only)')],
   '角亢 / 太微 (south)', min_ok=1)
ev('E500-27', 'cn-medieval-135', '0608-10-22', '0608-10-22', 'Chinese (Sui)',
   [ob('0608-10-22', CHA, asterism='五車', label='608-10-22 out at Wuche'),
    ob('0608-11-20', CHA, mansion='房', date_tol_days=25, date_step=3, label='608 vanished at Fang')],
   '五車 -> 文昌 -> 房', min_ok=2)
ev('E500-28', 'insular-002', '0614', '0614', 'Irish', [], 'none', noscan='year-only daytime star; not scannable')
ev('E500-29', 'cn-medieval-136', '0615-07-16', '0615-07-16', 'Chinese (Sui)',
   [ob('0615-07-16', CHA, asterism='文昌', date_tol_days=14, date_step=2, label='615-07 SE of Wenchang')], '文昌')
ev('E500-30', 'cn-medieval-137', '0617-07-23', '0617-07-23', 'Chinese (Sui)',
   [ob('0617-07-23', CHA, asterism='五帝座', date_tol_days=14, date_step=2, label='617-07 Wudizuo in Taiwei')], '太微五帝座')
ev('E500-31', 'cn-medieval-138', '0617-10-20', '0617-10-20', 'Chinese (Sui)',
   [ob('0617-10-20', CHA, mansion='室', date_tol_days=14, date_step=2, label='617-10 hui in Yingshi')], '室')
ev('E500-32', 'cn-tang-001;cn-tang-002;cn-tang-003', '0626-03-26', '0626-03-31', 'Chinese (Tang)',
   [ob('0626-03-26', CHA, ra_range=between('胃', '昴', '0626-03-26'), label='626-03-26 between Wei and Mao'),
    ob('0626-03-31', CHA, asterism='卷舌', label='626-03-31 at Juanshe')], '胃昴 -> 卷舌')
ev('E500-33', 'cn-tang-004;cn-tang-005;cn-tang-006;korea-japan-036', '0634-09-20', '0634-10-03', 'Chinese (Tang); Japanese',
   [ob('0634-09-22', CHA, ra_range=between('虛', '危', '0634-09-22'), label='634-09-22 Xu-Wei')], '虛危 (玄枵)', dur=11)
ev('E500-34', 'korea-japan-037', '0635-04-15', '0635-04-15', 'Japanese',
   [ob('0635-04-15', JP, sky='dawn_east', date_tol_days=15, date_step=3, label='635-04 seen in E')], 'E (assumed dawn)')
ev('E500-35', 'korea-japan-038;cn-tang-007', '0639-03-05', '0639-04-30', 'Japanese; Chinese (Tang)',
   [ob('0639-03-05', JP, sky='dusk_west', label='639-03-05 NW (Japan)'),
    ob('0639-04-30', CHA, ra_range=between('昴', '畢', '0639-04-30'), label='639-04-30 Bi-Mao')],
   'NW 639-03-05; 畢昴 639-04-30', min_ok=1, notes='may be two objects; min_ok=1')
ev('E500-36', 'korea-japan-039', '0640-02-15', '0640-02-15', 'Korean (Baekje)',
   [ob('0640-02-15', BAEK, sky='dusk_west', date_tol_days=15, date_step=3, label='640-01(lunar) NW')], 'NW (assumed evening)')
ev('E500-37', 'cn-tang-008', '0641-08-01', '0641-08-26', 'Chinese (Tang)',
   [ob('0641-08-01', CHA, asterism='郎位', label='641-08-01 Taiwei/Langwei')], '太微 郎位', dur=25)
ev('E500-38', 'korea-japan-040', '0642-08-09', '0642-08-09', 'Japanese', [], 'Moon', noscan='guest star entering the Moon: occultation, not scanned')
ev('E500-39', 'korea-japan-041', '0647-09-15', '0647-09-15', 'Korean (Silla)',
   [ob('0647-09-15', SILLA, date_tol_days=15, date_step=3, label='647-08(lunar) S (vis only)')], 'S')
ev('E500-40', 'cn-tang-009', '0663-09-29', '0663-10-01', 'Chinese (Tang)',
   [ob('0663-09-29', CHA, asterism='攝提', label='663-09-29 Left Sheti')], '左攝提', dur=2)
ev('E500-41', 'cn-tang-010;cn-tang-011;korea-japan-042', '0668-05-18', '0668-06-06', 'Chinese (Tang); Korean (Goguryeo)',
   [ob('0668-05-18', CHA, ra_range=between('昴', '畢', '0668-05-18'), sky='dawn_east', label='668-05-18 Bi-Mao NE'),
    ob('0668-05-24', CHA, asterism='五車', date_tol_days=6, date_step=2, label='668-05 at Wuche (THY)')],
   '畢昴 NE dawn; 五車', min_ok=2, dur=19)
ev('E500-42', 'korea-japan-043', '0672-10', '0672-10', 'Korean (Silla)', [], 'N', noscan='"seven comets" in N: aurora/meteors; not scanned')
ev('E500-43', 'insular-003', '0674-03-31', '0674-03-31', 'Irish', [], 'E-W arc', noscan='rainbow-like arc: aurora; not scanned')
ev('E500-44', 'cn-tang-012', '0675-11-04', '0675-11-04', 'Chinese (Tang)',
   [ob('0675-11-04', CHA, ra_range=between('角', '亢', '0675-11-04'), dec_range=(-60, -5), label='675-11-04 S of Jiao-Kang')], '角亢 south')
ev('E500-45', 'korea-japan-044;korea-japan-045;cn-tang-013;cn-tang-014;west-065;west-066;west-067;west-068', '0676-08-15', '0676-11-01', 'Chinese (Tang); Korean (Silla); Japanese; Lombard; Anglo-Saxon; Irish',
   [ob('0676-08-20', ITALY, sky='dawn_east', date_tol_days=10, date_step=2, label='676-08 E (Paul the Deacon)'),
    ob('0676-08-20', SILLA, asterism='北河', date_tol_days=12, date_step=2, label='676-07(lunar) Beihe-Jishui'),
    ob('0676-09-04', CHA, mansion='井', label='676-09-04 in Dongjing'),
    ob('0676-09-25', CHA, asterism='三台', date_tol_days=20, date_step=2, label='676-09/10 swept Zhongtai'),
    ob('0676-10-15', ENG, sky='dawn', date_tol_days=25, date_step=5, label='676 Aug-Nov morning (Bede)')],
   '東 dawn Aug; 北河/積水; 井 09-04; NE to 三台/文昌', min_ok=4, dur=58,
   lit='C/1743 X1 candidate 676 (Meyer & Kronk 2025, T~676-11-04); Kreutz suspect 676')
ev('E500-46', 'cn-tang-015;cn-tang-016;korea-japan-046', '0681-10-17', '0681-11-03', 'Chinese (Tang); Japanese',
   [ob('0681-10-17', CHA, asterism='天市', sky='dusk_west', label='681-10-17 Tianshi, W'),
    ob('0681-11-03', CHA, asterism='右旗', label='681-11-03 Right Banner of Hegu')], '天市 -> 河鼓右旗', dur=17)
ev('E500-47', 'cn-tang-017', '0683-04-20', '0683-05-15', 'Chinese (Tang)',
   [ob('0683-04-20', CHA, asterism='五車', dec_range=(38, 80), label='683-04-20 N of Wuche')], '五車北', dur=25)
ev('E500-48', 'korea-japan-047', '0683-11-15', '0683-11-15', 'Korean (Silla)',
   [ob('0683-11-15', SILLA, asterism='五車', date_tol_days=15, date_step=3, label='683-10(lunar) at Wuche')], '五車')
ev('E500-49', 'cn-tang-018;cn-tang-019;cn-tang-020;korea-japan-048', '0684-09-06', '0684-10-09', 'Chinese (Tang); Japanese',
   [ob('0684-09-06', CHA, sky='dusk_west', label='684-09-06 W evening'),
    ob('0684-09-07', JP, sky='dusk_west', label='684-09-07 NW (Japan)'),
    ob('0684-09-30', CHA, sky='dusk_west', date_tol_days=10, date_step=2, label='684-09/10 still in W')],
   'W/NW evening', lit='1P/Halley 684 (T 684-10-02, Yeomans & Kiang 1981)', dur=33)
ev('E500-50', 'cn-tang-021', '0684-11-11', '0684-11-11', 'Chinese (Tang)',
   [ob('0684-11-11', CHA, sky='dusk_west', label='684-11-11 star like half moon, W')], 'W', notes='nature unclear')
ev('E500-51', 'west-069', '0684-12-25', '0685-01-06', 'Lombard Italy',
   [ob('0684-12-31', ITALY, asterism='昴', date_tol_days=6, date_step=2, label='684-12-25..685-01-06 next to Pleiades')], 'Pleiades')
ev('E500-52', 'west-070', '0685-02', '0685-02', 'Lombard Italy', [], 'W->E at midday', noscan='daylight W->E: bolide; not scanned')
ev('E500-53', 'korea-japan-049', '0699-03-20', '0699-03-20', 'Korean (Silla)',
   [ob('0699-03-20', SILLA, sky='dawn_east', date_tol_days=15, date_step=3, label='699-02(lunar) E')], 'E (assumed dawn)')

# ---------------------------------------------------------------- candidates
def ystr_to_jd(s):
    s = s.strip().lstrip('+')
    neg = s.startswith('-')
    if neg: s = s[1:]
    p = s.split('-'); y = int(p[0]) * (-1 if neg else 1)
    return astro.jd_from_calendar(y, int(p[1]) if len(p) > 1 else 1, float(p[2]) if len(p) > 2 else 1)

cands = []   # dict(name, n, comet(dict for geometry), lo, hi, M1, mbest)
for r in csv.DictReader(open('/mnt/project-files/comets/orbits/predicted_returns.csv')):
    if r['win_3sig_lo'] in ('', None) or not r['nbody_q']:
        continue
    try:
        lo, hi = ystr_to_jd(r['win_3sig_lo']), ystr_to_jd(r['win_3sig_hi'])
    except Exception:
        continue
    if hi < jd('0498-01-01') or lo > jd('0701-12-31'):
        continue
    if r['name'].startswith(('1P/', '109P/', '55P/', '12P/')):
        continue
    mb = float(r['m_best']) if r['m_best'] else 99
    q = float(r['nbody_q']); P = float(r['nbody_P_osc_y'])
    a = P ** (2 / 3); e = 1 - q / a
    c = dict(name=r['name'], q=q, e=e, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']),
             tp=float(r['T_nbody_jd']), M1=float(r['M1'] or 6))
    cands.append(dict(name=r['name'], n=int(r['n_back']), comet=c, lo=lo, hi=hi, M1=c['M1'], mbest=mb,
                      T_nom=r['T_nbody'], naked=r['naked_eye']))
cache = json.load(open(CODE + 'match-500-699_nbody_cache.json'))
M1P = {'1P/Halley': 5.5, '109P/Swift-Tuttle': 4.0, '55P/Tempel-Tuttle': 9.0, '12P/Pons-Brooks': 5.0}
for name, ps in cache.items():
    base = match.load_comet(name)
    for k, p in enumerate(ps):
        if not (jd('0497-01-01') < p['T'] < jd('0703-01-01')):
            continue
        n = k + 1
        half = max(1.0, 0.003 * n * base['per_y']) * 365.25
        c = dict(name=name, q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'], tp=p['T'], M1=M1P[name])
        cands.append(dict(name=name, n=n, comet=c, lo=p['T'] - half, hi=p['T'] + half, M1=M1P[name], mbest=-9,
                          T_nom=p['T_str'], naked='periodic'))

skipped = [c for c in cands if c['mbest'] > MAGLIM + 0.5]
cands = [c for c in cands if c['mbest'] <= MAGLIM + 0.5]

# ---------------------------------------------------------------- scanning
def vis_span(comet, T, d0, site=CHA):
    """contiguous days around d0 where m<=MAGLIM and elong>=15 (approx. naked-eye visibility)."""
    days = np.arange(-200, 201, 1.0)
    ok = []
    for dd in days:
        o = O(d0 + dd, lat=site[0], lon=site[1], mag_limit=MAGLIM)
        r = match.evaluate_obs(comet, o, np.array([T]))
        ok.append(bool(r['mag_ok'][0] and r['elong_ok'][0]))
    ok = np.array(ok); i0 = 200
    if not ok[i0]:
        return 0, None
    a = i0
    while a > 0 and ok[a - 1]: a -= 1
    b = i0
    while b < len(ok) - 1 and ok[b + 1]: b += 1
    return b - a + 1, float(min(match.evaluate_obs(comet, O(d0 + dd, mag_limit=99), np.array([T]))['mag'][0] for dd in days[a:b + 1:3]))

rows = []
t0 = time.time()
log = []
for e in E:
    base = dict(event_id=e['id'], record_ids=e['recs'], date_first=e['d1'], date_last=e['d2'], cultures=e['cult'],
                positions_used=e['pos'], literature_ref=e['lit'])
    if e['noscan']:
        rows.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=0,
                         window_fraction='', peak_mag='', classification='UNMATCHED', notes=e['noscan']))
        continue
    d1 = jd(e['d1']); d2 = jd(e['d2'])
    nobs = len(e['obs']); mok = e['min_ok'] or nobs
    posless = all(o.mansion is None and o.asterism is None and o.ra_range is None for o in e['obs'])
    hits = []
    for c in cands:
        lo = max(c['lo'], d1 - 365.25); hi = min(c['hi'], d2 + 365.25)
        if hi <= lo:
            continue
        res = match.scan(c['comet'], e['obs'], lo, hi, step=STEP_COARSE, min_ok=mok)
        if not res['solutions']:
            continue
        # refine each coarse interval at 0.25 d
        grid = np.concatenate([np.arange(s['T_start'] - 4, s['T_end'] + 4.01, STEP_FINE) for s in res['solutions']])
        grid = np.unique(grid)
        rf = match.scan(c['comet'], e['obs'], T_grid=grid, min_ok=mok)
        if not rf['solutions']:
            continue
        nfit_days = rf['mask'].sum() * STEP_FINE
        width = c['hi'] - c['lo']
        best = min(rf['solutions'], key=lambda s: (-s['n_ok'], s['total_sep']))
        span, pk = vis_span(c['comet'], best['T_best'], d1)
        rng = '; '.join(f"{s['T_start_str'][:10]}..{s['T_end_str'][:10]}" for s in sorted(rf['solutions'], key=lambda s: s['T_start'])[:6])
        if len(rf['solutions']) > 6: rng += f' (+{len(rf["solutions"]) - 6} more)'
        hits.append(dict(c=c, best=best, frac=nfit_days / width, fitdays=nfit_days, sfrac=nfit_days / (hi - lo), rng=rng, span=span, pk=pk,
                         failed=best['failed']))
    log.append(f"{e['id']}: {len(hits)} fitting comet-returns")
    if not hits:
        rows.append(dict(base, comet='', return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=nobs,
                         window_fraction='', peak_mag='', classification='UNMATCHED',
                         notes=('no comet in set fits' + ('; ' + e['notes'] if e['notes'] else ''))))
        continue
    for h in sorted(hits, key=lambda h: h['frac']):
        c = h['c']
        lit = e['lit']
        if c['name'] == '1P/Halley' and 'Halley' in lit:
            cl = 'KNOWN-CONFIRMED'
        elif 'C/1743 X1' in lit and 'C/1743 X1' in c['name']:
            cl = 'KNOWN-CONFIRMED'
        else:
            cl = 'NEW-CANDIDATE'
        flags = []
        if posless: flags.append('WEAK: no position (visibility/direction only)')
        if h['failed']: flags.append('failed obs: ' + ', '.join(h['failed']))
        if e['dur']: flags.append(f"recorded duration ~{e['dur']} d vs model m<={MAGLIM} span {h['span']} d")
        if e['notes']: flags.append(e['notes'])
        flags.append(f"nominal T {c['T_nom']} (3sig window {astro.fmt_jd(c['lo'])[:10]}..{astro.fmt_jd(c['hi'])[:10]}); M1={c['M1']}; fit {h['fitdays']:.1f} d = {h['fitdays']/365.25:.3g} yr; fraction of the scanned (event +-1 yr) T range that fits = {h['sfrac']:.3g}")
        b = h['best']
        rows.append(dict(base, comet=c['name'], return_n=c['n'], T_best=b['T_best_str'][:16], T_range_fit=h['rng'],
                         n_obs_ok=b['n_ok'], n_obs_total=nobs, window_fraction=f"{h['frac']:.4g}",
                         peak_mag=(f"{h['pk']:.1f}" if h['pk'] is not None else ''), classification=cl,
                         notes=' | '.join(flags)))
    # literature check: if event has a literature link but that comet did not fit -> contradicted
    if 'Halley' in e['lit'] and not any(h['c']['name'] == '1P/Halley' for h in hits):
        rows.append(dict(base, comet='1P/Halley', return_n='', T_best='', T_range_fit='', n_obs_ok=0, n_obs_total=nobs,
                         window_fraction='', peak_mag='', classification='KNOWN-CONTRADICTED', notes='Halley did not fit in scan'))
    print(e['id'], len(hits), f'{time.time() - t0:.0f}s', flush=True)

cols = 'event_id,record_ids,date_first,date_last,cultures,positions_used,comet,return_n,T_best,T_range_fit,n_obs_ok,n_obs_total,window_fraction,peak_mag,classification,literature_ref,notes'.split(',')
with open(OUTDIR + 'match-500-699.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
    for r in rows: w.writerow(r)
json.dump(dict(log=log, n_cands=len(cands), skipped=[(c['name'], c['n'], c['mbest']) for c in skipped],
               cands=[(c['name'], c['n'], c['T_nom']) for c in cands], runtime_s=time.time() - t0),
          open(CODE + 'match-500-699_runinfo.json', 'w'), indent=1, ensure_ascii=False)
print('done', time.time() - t0)
