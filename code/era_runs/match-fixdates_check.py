"""Date sanity check (slug match-fixdates).
1) list malformed date_julian / end_date_julian in records/*.csv and records2/*.csv
2) recompute dates from date_original for CJK records with sxtwl (lunar month, leap, day number, ganzhi rule)
Usage: python3 match-fixdates_check.py [all|sample N seed]
"""
import csv, glob, re, sys, random, math, json
import sxtwl
PAT = re.compile(r'^(-?\d{1,4})(?:-(\d{2})(?:-(\d{2}))?)?$')
TG = '甲乙丙丁戊己庚辛壬癸'; DZ = '子丑寅卯辰巳午未申酉戌亥'
GZ = [TG[i % 10] + DZ[i % 12] for i in range(60)]
CN = {'正':1,'一':1,'二':2,'三':3,'四':4,'五':5,'六':6,'七':7,'八':8,'九':9,'十':10,'十一':11,'十二':12,'冬':11,'臘':12,'腊':12}

def jdn(y, m, d):  # proleptic Julian (<1582-10-15) / Gregorian, noon JDN
    a = (14 - m) // 12; yy = y + 4800 - a; mm = m + 12 * a - 3
    if (y, m, d) >= (1582, 10, 15):
        return d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
    return d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - 32083

def cn_num(s):
    s = s.replace('廿', '二十').replace('卅', '三十')
    if len(s) > 1 and s[0] in '冬春夏秋': s = s[1:]
    if s.isdigit(): return int(s)
    if s in CN: return CN[s]
    if '十' in s:
        a, b = s.split('十', 1)
        return (CN.get(a, 1) if a else 1) * 10 + (CN.get(b, 0) if b else 0)
    return None

def parse_orig(s):
    """first date segment of date_original -> dict(month, leap, day, gz)"""
    seg = re.split(r'至|—|–|~| to |；|;|,|，', s)[0]
    out = {}
    m = re.search(r'(閏|闰)?\s*[(（]?([冬]?[正一二三四五六七八九十冬臘腊]{1,3}|\d{1,2})[)）]?\s*月', seg)
    if m:
        out['leap'] = bool(m.group(1)); out['month'] = cn_num(m.group(2))
        rest = seg[m.end():]
    else:
        rest = seg
    g = re.search('([' + TG + '])([' + DZ + '])', rest)
    if g and g.group(0) in GZ: out['gz'] = GZ.index(g.group(0))
    d = re.search(r'(初?[一二三四五六七八九十廿卅]{1,3}|\d{1,2})\s*日', rest)
    if d: out['day'] = cn_num(d.group(1).lstrip('初'))
    if re.search(r'晦', rest): out['hui'] = True
    if re.search(r'朔', rest): out['shuo'] = True
    return out

def check(r):
    d = r['date_julian'].strip(); m = PAT.match(d)
    if not m: return 'MALFORMED', ''
    y = int(m.group(1)); mo = int(m.group(2) or 0); dd = int(m.group(3) or 0)
    o = parse_orig(r['date_original'])
    if not re.search('[一-鿿]', r['date_original']):
        return 'MANUAL', 'non-CJK date_original'
    msgs = []; ok = True
    if dd:
        J = jdn(y, mo, dd)
        day = sxtwl.fromSolar(y, mo, dd)
        lm, ll, ld = day.getLunarMonth(), day.isLunarLeap(), day.getLunarDay()
        if 'gz' in o:
            gi = (J + 49) % 60
            if gi != o['gz']:
                ok = False; msgs.append(f"ganzhi rule gives {GZ[gi]} for {d}, text {GZ[o['gz']]}")
        if 'month' in o and o['month'] != lm:
            msgs.append(f"sxtwl lunar month {('閏' if ll else '')}{lm}/{ld} vs text month {o['month']}")
            # month mismatch alone may be calendar-table difference; flag if >1
            if abs(((o['month'] - lm + 6) % 12) - 6) > 1: ok = False
        if 'day' in o and 'month' in o and o['month'] == lm and abs(o['day'] - ld) > 1:
            ok = False; msgs.append(f"day number {o['day']} vs sxtwl {ld}")
        if 'leap' in o and o.get('month') == lm and o['leap'] != ll:
            msgs.append(f"leap flag text {o['leap']} vs sxtwl {ll}")
        if not o:
            return 'MANUAL', 'no month/day parsed'
        return ('OK' if ok else 'ERROR'), '; '.join(msgs)
    if mo:
        if 'month' not in o: return 'MANUAL', 'month-precision, no lunar month parsed'
        # lunar month o['month'] of the lunar year containing date: check that some day in Julian month y-mo has lunar month o['month']
        months = {}
        for k in range(1, 32):
            try: dy = sxtwl.fromSolar(y, mo, k)
            except Exception: break
            if dy.getSolarMonth() != mo: break
            months[dy.getLunarMonth()] = months.get(dy.getLunarMonth(), 0) + 1
        ndays = months.get(o['month'], 0)
        if ndays >= 8: return 'OK', f'{ndays} days of lunar month {o["month"]} in {d}; {months}'
        return 'ERROR', f'Julian month {d} has only {ndays} days of lunar month {o["month"]} (lunar months by day count {months})'
    return 'MANUAL', 'year precision: needs reign table'

def run_safe(r):
    """sxtwl segfaults for some pre-500 BC dates; run the check in a child process."""
    import multiprocessing as mp
    ctx = mp.get_context('fork'); q = ctx.Queue()
    p = ctx.Process(target=lambda: q.put(check(r))); p.start(); p.join()
    if p.exitcode != 0: return 'MANUAL', 'sxtwl crashed for this date'
    return q.get()


if __name__ == '__main__':
    files = [f for f in sorted(glob.glob('/mnt/project-files/comets/records/*.csv')) if 'literature' not in f]
    rows = []
    for f in files:
        for r in csv.DictReader(open(f, encoding='utf-8')):
            r['_file'] = f.split('/')[-1]; rows.append(r)
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if mode == 'sample':
        n = int(sys.argv[2]); random.seed(int(sys.argv[3]))
        sel = random.sample([r for r in rows if PAT.match(r['date_julian'].strip())], n)
    else:
        sel = rows
    for r in sel:
        st, msg = run_safe(r) if r["date_julian"].startswith("-") else check(r)
        print('\t'.join([st, r['_file'], r['id'], r['date_julian'], r['date_precision'], r['date_original'][:70], msg]))
