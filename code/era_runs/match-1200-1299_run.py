# match-1200-1299: record-to-orbit matching for records dated 1200-1299 AD.
# Usage: python3 -I match-1200-1299_run.py [EVENT_ID ...]
# Writes /tmp/m1200_results.json; match-1200-1299_write.py turns it into the CSV.
import sys, os, json, csv, math, time
sys.path.insert(0, '/mnt/project-files/comets/orbits/code')
os.chdir('/mnt/project-files/comets/orbits/code')
import numpy as np
import match, astro
from match import Observation

ORB = '/mnt/project-files/comets/orbits/'
STEP_COARSE = 2.0
STEP_FINE = 0.25

# ---- sites (lat, lon E)
HZ = (30.25, 120.17)   # Lin'an/Hangzhou (Southern Song)
KF = (34.8, 114.3)     # Kaifeng (Jin after 1214)
DD = (39.9, 116.4)     # Zhongdu/Dadu (Jin before 1214, Yuan)
KS = (37.9, 126.6)     # Kaesong / Ganghwa (Goryeo)
KY = (35.0, 135.8)     # Kyoto
MO = (36.3, 43.1)      # Mosul
CA = (30.0, 31.2)      # Cairo
DM = (33.5, 36.3)      # Damascus
MR = (37.4, 46.2)      # Maragha / NW Iran
TL = (21.03, 105.85)   # Thang Long (Dai Viet)
# v3 (2nd resume): E1265 added (records2/arabic.csv arabic-021/022); arabic-023 joined to E1232
# v2 (resume 2026-12-15): records2 / deep-goryeo records added; stale records2 ids fixed; results file moved to matches/code


def O(date, site, label, **kw):
    return Observation(date=date, lat=site[0], lon=site[1], label=label, **kw)


J = dict(frame='j2000')
# Events: id -> dict(records, obs, min_ok, note)
EVENTS = {
 'E1203': dict(rec='cn-song-105;cn-song-106', note='guest star in Wei, no motion, no tail: nova-like', obs=[
    O('1203-07-28', HZ, 'cn-song-105 Wei', mansion='尾'),
    O('1203-08-06', HZ, 'cn-song-105 jiazi still Wei', mansion='尾')]),
 'E1210a': dict(rec='cn-song-107', note='Jin, 2nd month Da\'an 2, guest star entered Ziwei (red dragon; maybe aurora/meteor)', obs=[
    O('1210-03-01', DD, 'cn-song-107 Ziwei', asterism='紫微', date_tol_days=25, date_step=2)]),
 'E1210b': dict(rec='korea-japan-112', note='beside 3rd star of Tianshi W wall (kappa Her taken)', obs=[
    O('1210-10-19', KS, 'kj-112 Tianshi W3 dusk', ra=242.2, dec=17.0, radius=8, sky='dusk_west', **J)]),
 'E1218': dict(rec='cn-song-108', note='Chiyou banner across the sky; no position', obs=[
    O('1218-06-07', HZ, 'cn-song-108 no position', mag_limit=3.0)]),
 'E1220a': dict(rec='korea-japan-113;korea-japan-114;korea-japan-115', min_ok=2,
    note='Goryeo comets Jan-Mar 1220; 鉤 taken as 天鉤 (Cep) to agree with Tengshe; Jeolyo 鉤鈐 (Sco) would be far south', obs=[
    O('1220-01-27', KS, 'kj-113 W Tengshe', asterism='騰蛇', sky='dusk_west'),
    O('1220-02-06', KS, 'kj-114 Gou(=Tiangou Cep)', ra=320.0, dec=66.0, radius=8, **J),
    O('1220-03-21', KS, 'kj-115 Xuanyuan', asterism='軒轅')]),
 'E1220b': dict(rec='korea-japan-116', note='comet at Beidou, month only', obs=[
    O('1220-12-15', KS, 'kj-116 Beidou', asterism='北斗', date_tol_days=15, date_step=2)]),
 'E1221': dict(rec='cn-song-109', note='long star, no position', obs=[
    O('1221-03-30', HZ, 'cn-song-109 no position')]),
 'E1222': dict(rec='korea-japan-117;korea-japan-118;korea-japan-119;korea-japan-120;korea-japan-121;korea-japan-122;cn-song-110;cn-song-111;cn-song-112;cn-song-113;west-118;vietnam-022;rus-slavic-013;rus-slavic-014',
    min_ok=7, note='Halley 1222 (calibration). 09-25 uses Song benji "emerged in Di" (cn-song-112); treatise You Sheti (cn-111) copies the Jin first-sighting position of 09-10', obs=[
    O('1222-09-03', KS, 'kj-117 Santai', asterism='三台'),
    O('1222-09-06', KS, 'kj-118 NW dusk', sky='dusk_west'),
    O('1222-09-08', KY, 'kj-120 WNW dusk', sky='dusk_west'),
    O('1222-09-10', KF, 'cn-song-110 Kang/YouSheti/Zhouding', ra_range=None, ra=205.0, dec=10.0, radius=14, sky='dusk_west', **J),
    O('1222-09-25', HZ, 'cn-song-112 Di (benji)', mansion='氐'),
    O('1222-09-29', MO, 'west-118 dawn E', sky='dawn_east', date_tol_days=1),
    O('1222-09-29', KY, 'kj-122 SW dusk', sky='dusk_west'),
    O('1222-10-15', MO, 'west-118 evening W', sky='dusk_west', date_tol_days=6, date_step=2),
    O('1222-09-21', TL, 'vietnam-022 SW (8th month)', sky='dusk_west', date_tol_days=14, date_step=2)]),
 'E1224': dict(rec='cn-song-114', note='guest star trespassed Wei: nova-like', obs=[
    O('1224-07-11', HZ, 'cn-song-114 Wei', mansion='尾')]),
 'E1230': dict(rec='korea-japan-123;korea-japan-124;cn-song-115;cn-song-116;cn-song-117',
    note='C/1230 X1. Jin record cn-song-117 re-dated: gengyin in the 11th (not 12th) month = 1230-12-08, then yiwei 12-13, wushen 12-26, guichou 12-31 (ganzhi checked); track Cyg->Lyr->Her/Oph->Sco agrees with Song Tianshi 12-15', obs=[
    O('1230-12-06', KY, 'kj-123 first seen (no pos)'),
    O('1230-12-08', KF, 'cn-117 below Tianjin', asterism='天津', asterism_slop=8),
    O('1230-12-09', KF, 'cn-117 NE, S of Vega', asterism='織女', asterism_slop=8, sky='dawn'),
    O('1230-12-13', KF, 'cn-117 entered Tianshi', asterism='天市'),
    O('1230-12-15', HZ, 'cn-song-115 below Tusi', ra=278.0, dec=15.0, radius=10, **J),
    O('1230-12-31', KF, 'cn-117 N of Fang', ra=241.0, dec=-17.0, radius=8, **J),
    O('1231-03-20', HZ, 'cn-song-115 still visible ~03-30', mag_limit=5.0, date_tol_days=10, date_step=5)]),
 'E1232': dict(rec='cn-song-118;cn-song-119;cn-song-120;korea-japan-125;arabic-023', note='C/1232 T1, morning E, Jiao/Zhen moving S', obs=[
    O('1232-10-17', KF, 'cn-119 Jiao/Zhen dawn E', ra=198.0, dec=-10.0, radius=14, sky='dawn_east', **J),
    O('1232-10-18', HZ, 'cn-120 Jiao', mansion='角', sky='dawn'),
    O('1232-10-19', KY, 'kj-125 ESE', sky='dawn_east'),
    O('1232-11-12', KF, 'cn-119 SE again 4 zhang', sky='dawn', date_tol_days=4, date_step=2),
    O('1232-12-02', HZ, 'cn-118 last (no pos)', mag_limit=5.0)]),
 'E1240': dict(rec='korea-japan-126;cn-song-121;cn-song-122', note='C/1240 B1, Peg -> Cas evening', obs=[
    O('1240-01-27', KY, 'kj-126 WSW dusk', sky='dusk_west'),
    O('1240-01-31', HZ, 'cn-121 Yingshi', mansion='室', sky='dusk'),
    O('1240-02-23', HZ, 'cn-122 Wangliang 2nd star', ra=2.3, dec=59.1, radius=5, **J),
    O('1240-03-31', HZ, 'cn-121 last (no pos)', mag_limit=5.0)]),
 'E1240b': dict(rec='cn-song-123', note='guest star in Wei: nova-like', obs=[
    O('1240-08-17', HZ, 'cn-song-123 Wei', mansion='尾')]),
 'E1241': dict(rec='korea-japan-127', note='comet-form / fire pillar; no position (12P 1241 candidate per Kobayashi)', obs=[
    O('1241-03-17', KY, 'kj-127 no position')]),
 'E1245': dict(rec='korea-japan-128;korea-japan-129;korea-japan-130', note='Japanese 1245 guest star -> comet Dou -> Niu -> Shi/Bi', obs=[
    O('1245-02-25', KY, 'kj-128 Dou du', mansion='斗', date_tol_days=1),
    O('1245-02-28', KY, 'kj-129 Niu du', mansion='牛', date_tol_days=1),
    O('1245-03-30', KY, 'kj-130 Shi/Bi boundary dawn', mansion='壁', du=0, du_tol=4, sky='dawn_east', date_tol_days=1)]),
 'E1264': dict(rec='cn-song-124;cn-song-125;cn-song-126;cn-song-127;korea-japan-131;korea-japan-132;korea-japan-133;korea-japan-134;west-119;india-tibet-012;persian-ottoman-other-005;persian-ottoman-other-006;rus-slavic-015;rus-slavic-016;vietnam-025',
    note='Great comet C/1264 N1 (catalogued from its own parabolic orbit, not in elements.csv)', obs=[
    O('1264-07-26', HZ, 'cn-125 Liu dawn', mansion='柳', sky='dawn_east'),
    O('1264-07-31', HZ, 'cn-125 Gui', mansion='鬼'),
    O('1264-08-02', HZ, 'cn-125 Jing', mansion='井'),
    O('1264-08-19', HZ, 'cn-125 Shen', mansion='參'),
    O('1264-09-14', HZ, 'cn-125 Shen again', mansion='參', mag_limit=5.0),
    O('1264-08-05', DM, 'west-119 E of lambda Ori', ra=90.0, dec=10.0, radius=10, sky='dawn_east', date_tol_days=8, date_step=2, **J),
    O('1264-10-05', KS, 'kj-134 last seen (no pos)', mag_limit=5.0)]),
 'E1265': dict(rec='arabic-021;arabic-022', note='al-Yunini/Dhahabi: comet rose in the east 8 Shawwal 663 AH (1265-07-24), ~36-40 days; year firm by weekday check; no East Asian parallel (v3)', obs=[
    O('1265-07-24', DM, 'arabic-021 rose in E (dawn)', sky='dawn_east'),
    O('1265-08-29', DM, 'arabic-021 last ~mid Dhu l-Qa`da', mag_limit=5.0, date_tol_days=4, date_step=2)]),
 'E1266': dict(rec='korea-japan-135;korea-japan-136;rus-slavic-017;rus-slavic-018', note='Goryeo comet dawn E then in Shi', obs=[
    O('1266-01-21', KS, 'kj-135 E dawn', sky='dawn_east'),
    O('1266-02-03', KS, 'kj-136 Shi', mansion='室')]),
 'E1270': dict(rec='persian-ottoman-other-007', note='Nakhchivan 669 AH (1270-71), west, did not move; year only', obs=[
    O('1271-01-01', MR, 'pers-015 W dusk', sky='dusk_west', date_tol_days=180, date_step=5)]),
 'E1273a': dict(rec='korea-japan-137', note='Goryeo comet in the east 1273-02-17 (Hasegawa & Nakano 153P 1273 proposal presumably refers to this or cn-song-128)', obs=[
    O('1273-02-17', KS, 'kj-137 E dawn', sky='dawn_east')]),
 'E1273b': dict(rec='cn-song-128', min_ok=3, note='Yuan fast guest star 04-09..~04-30 Bi/Wuche->Wenchang->Dipper handle->Genghe->Zuo Sheti (51 d after kj-137, different sky; kept separate)', obs=[
    O('1273-04-09', DD, 'cn-128 Bi du N of Wuche', mansion='畢', dec_range=(40.0, 70.0)),
    O('1273-04-13', DD, 'cn-128 Wenchang', asterism='文昌', date_tol_days=3),
    O('1273-04-20', DD, 'cn-128 Dipper handle/Genghe', asterism='杓', asterism_slop=8, date_tol_days=5),
    O('1273-04-29', DD, 'cn-128 Zuo Sheti (end, 21 d)', ra=220.7, dec=15.6, radius=6, date_tol_days=2, **J)]),
 'E1274': dict(rec='cn-song-129', note='star in W, curved like a worm; no position', obs=[
    O('1274-10-30', HZ, 'cn-129 W dusk', sky='dusk_west')]),
 'E1277': dict(rec='cn-song-130', note='Yuan comet NE 4 chi', obs=[
    O('1277-03-09', DD, 'cn-130 NE dawn', sky='dawn_east')]),
 'E1293': dict(rec='cn-ming-001;korea-japan-138;korea-japan-139;korea-japan-140;vietnam-026', min_ok=3, note='C/1293 V1', obs=[
    O('1293-11-07', DD, 'cn-ming-001 Ziwei', asterism='紫微'),
    O('1293-11-21', KS, 'kj-138 E dawn', sky='dawn_east'),
    O('1293-11-25', KS, 'kj-139 Taiwei left gate', ra=187.7, dec=-1.0, radius=6, **J),
    O('1293-12-23', KS, 'kj-140 near Ziwei->Beidou', asterism='北斗', asterism_slop=8)]),
 'E1297a': dict(rec='korea-japan-141;korea-japan-142', note='Goryeo comet in Dongjing 6 days', obs=[
    O('1297-03-12', KS, 'kj-141 Jing', mansion='井'),
    O('1297-03-25', KS, 'kj-142 Jing', mansion='井')]),
 'E1297b': dict(rec='cn-ming-002', note='yaoxing in Kui', obs=[
    O('1297-09-14', DD, 'cn-ming-002 Kui', mansion='奎'),
    O('1297-09-18', DD, 'cn-ming-002 Kui again', mansion='奎')]),
 'E1299': dict(rec='west-120;west-121;cn-ming-003;korea-japan-143;vietnam-027', min_ok=4, note='Jan 1299 comet; Egypt Taurus/Gemini, Yuan Columba', obs=[
    O('1299-01-15', CA, 'west-120 (no pos)'),
    O('1299-01-21', CA, 'west-121 lambda 55-65 (RA of date)', ra_range=(50.0, 68.0), date_tol_days=5, date_step=1),
    O('1299-01-24', DD, 'cn-ming-003 below Zi/Sun (Col)', ra=90.0, dec=-42.0, radius=10, **J),
    O('1299-01-24', KS, 'kj-143 south (no pos)'),
    O('1299-01-04', TL, 'vietnam-027 east (12th month)', sky='dawn_east', date_tol_days=14, date_step=2)]),
}

# events without any usable position (written as UNMATCHED/untestable by match-1200-1299_write.py)
UNTESTABLE = {
 'E1210c': dict(rec='vietnam-019;vietnam-020', d1='1210-07-23', d2='1210-08-21', cult='Vietnamese', note='7th month, no position'),
 'E1218v': dict(rec='vietnam-021', d1='1218-03-28', d2='1218-04-26', cult='Vietnamese', note='3rd month, southwest; no stellar position (2 months before Song cn-song-108; kept separate)'),
 'E1225': dict(rec='vietnam-023', d1='1225', d2='1225', cult='Vietnamese', note='summer, year only'),
 'E1264v': dict(rec='vietnam-024', d1='1264-02-29', d2='1264-03-28', cult='Vietnamese', note='2nd month, northeast; no stellar position; 5 months before C/1264 N1'),
}

PERIODIC_NBODY = '/mnt/project-files/comets/matches/code/match-1200-1299_periodic.json'


def ydate(s):
    s = s.strip().lstrip('+')
    neg = s.startswith('-')
    return astro.parse_date(('-' if neg else '') + s.lstrip('-').split('.')[0] if not neg else s)


def load_candidates():
    """List of candidate (name, n_back, comet-dict with return orientation, win_lo, win_hi, T_nom, source)."""
    cands = []
    els = {r['name']: r for r in csv.DictReader(open(ORB + 'elements.csv', encoding='utf-8'))}
    periodic = ('1P/', '109P/', '55P/', '12P/')
    for r in csv.DictReader(open(ORB + 'predicted_returns.csv', encoding='utf-8')):
        if r['name'].startswith(periodic) or not r['win_3sig_lo'] or r['T_nbody'].startswith('before'):
            continue
        try:
            lo = astro.parse_date(r['win_3sig_lo']); hi = astro.parse_date(r['win_3sig_hi'])
        except Exception:
            continue
        if hi < astro.parse_date('1190-01-01') or lo > astro.parse_date('1310-01-01'):
            continue
        c = match.load_comet(r['name'])
        q = float(r['nbody_q']); P = float(r['nbody_P_osc_y'])
        a = P ** (2 / 3)
        c.update(q=q, e=1 - q / a, i=float(r['nbody_i']), om=float(r['nbody_om']), w=float(r['nbody_w']))
        cands.append(dict(name=r['name'], n=int(r['n_back']), comet=c, lo=lo, hi=hi,
                          Tnom=float(r['T_nbody_jd']), naked=r['naked_eye']))
    nb = json.load(open(PERIODIC_NBODY))
    for name, ps in nb.items():
        c0 = match.load_comet(name)
        for k, p in enumerate(ps):
            c = dict(c0); c.update(q=p['q'], e=p['e'], i=p['i'], om=p['om'], w=p['w'])
            nyears = (c0['tp'] - p['T']) / 365.25
            half = max(0.005 * nyears, 1.0) * 365.25
            cands.append(dict(name=name, n=round(nyears / c0['per_y']), comet=c, lo=p['T'] - half,
                              hi=p['T'] + half, Tnom=p['T'], naked='periodic'))
    return cands


def run_event(eid, ev, cands):
    obs = ev['obs']
    n = len(obs)
    min_ok = ev.get('min_ok', n)
    jds = [o.jd_ut() for o in obs]
    d0, d1 = min(jds), max(jds)
    rows = []
    for cd in cands:
        lo = max(cd['lo'], d0 - 400); hi = min(cd['hi'], d1 + 400)
        if hi <= lo:
            continue
        res = match.scan(cd['comet'], obs, lo, hi, step=STEP_COARSE, min_ok=min_ok)
        if not res['solutions']:
            continue
        # refine each coarse interval at 0.25 d
        matched_days = 0.0; sols = []
        for s in res['solutions']:
            r2 = match.scan(cd['comet'], obs, s['T_start'] - STEP_COARSE, s['T_end'] + STEP_COARSE,
                            step=STEP_FINE, min_ok=min_ok)
            matched_days += r2['mask'].sum() * STEP_FINE
            sols += r2['solutions']
        if not sols:
            continue
        sols.sort(key=lambda s: (-s['n_ok'], s['total_sep']))
        b = sols[0]
        win_days = cd['hi'] - cd['lo']
        rows.append(dict(event=eid, comet=cd['name'], n=cd['n'], naked=cd['naked'],
                         T_best=b['T_best_str'], T_best_jd=b['T_best'],
                         T_range=';'.join(f"{s['T_start_str'][:11]}..{s['T_end_str'][:11]}" for s in sorted(sols, key=lambda s: s['T_start'])[:6]),
                         n_intervals=len(sols),
                         n_ok=b['n_ok'], n_tot=n, matched_days=matched_days, win_days=win_days,
                         window_fraction=matched_days / win_days,
                         peak_mag=min(o['mag'] for o in b['obs']),
                         failed=b['failed'], Tnom=astro.fmt_jd(cd['Tnom'], True),
                         obs=[(o['label'], round(o['ra_date'], 1), round(o['dec_date'], 1), o['mansion'][0], round(o['mag'], 1), round(o['elong']), round(o['delta'], 2)) for o in b['obs']]))
    return rows


if __name__ == '__main__':
    t0 = time.time()
    cands = load_candidates()
    print(len(cands), 'candidate returns', flush=True)
    want = sys.argv[1:] or list(EVENTS)
    out = {}
    RES = '/mnt/project-files/comets/matches/code/match-1200-1299_results.json'
    if os.path.exists(RES):
        out = json.load(open(RES))
    out.pop('E1273', None)  # superseded by E1273a/E1273b
    for eid in want:
        t1 = time.time()
        rows = run_event(eid, EVENTS[eid], cands)
        out[eid] = rows
        print(f'{eid}: {len(rows)} fits ({time.time()-t1:.0f}s)', flush=True)
        for r in sorted(rows, key=lambda r: r['window_fraction']):
            print(f"   {r['comet']} n={r['n']} T={r['T_best'][:11]} ok {r['n_ok']}/{r['n_tot']} frac {r['window_fraction']:.4f} ({r['matched_days']:.0f}d/{r['win_days']:.0f}d) m={r['peak_mag']:.1f} [{r['naked']}] fail={r['failed']}")
        json.dump(out, open(RES, 'w'), default=float, ensure_ascii=False)
    print('total', round(time.time() - t0), 's')
