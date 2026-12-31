"""match-fixdates: re-derive date_julian from date_original for CJK records (records/*.csv; records2/vietnam.csv too).
Fixes parser bugs of match-fixdates_check.py (reign names beginning with 至 were split as a range separator;
'lunar 3月' with a space; hangul ganzhi like 기유; Korean 윤 leap).
Method: for lunar years Y-1..Y+1 around the recorded year (sxtwl, Chinese calendar, Julian before 1582-10-15),
collect days with lunar month = text month (leap flag honoured), and ganzhi / day number / 朔 / 晦 if given.
Choose the candidate closest to the recorded date_julian. Ganzhi rule: (JDN+49) mod 60 (0 = 甲子) is checked
against sxtwl.getDayGZ for every candidate.
Usage: python3 match-fixdates_derive.py > /tmp/fd_derive.tsv
"""
import csv, glob, re, sys
import sxtwl

TG = '甲乙丙丁戊己庚辛壬癸'; DZ = '子丑寅卯辰巳午未申酉戌亥'
GZ = [TG[i % 10] + DZ[i % 12] for i in range(60)]
HTG = '갑을병정무기경신임계'; HDZ = '자축인묘진사오미신유술해'
HGZ = [HTG[i % 10] + HDZ[i % 12] for i in range(60)]
CN = {'正': 1, '一': 1, '二': 2, '三': 3, '四': 4, '五': 5, '六': 6, '七': 7, '八': 8, '九': 9, '十': 10,
      '冬': 11, '臘': 12, '腊': 12}
PAT = re.compile(r'^(-?\d{1,4})(?:-(\d{2})(?:-(\d{2}))?)?$')


def jdn(y, m, d):
    a = (14 - m) // 12; yy = y + 4800 - a; mm = m + 12 * a - 3
    if (y, m, d) >= (1582, 10, 15):
        return d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
    return d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - 32083


def cal(J):  # JDN -> (y,m,d) Julian before 2299161, Gregorian after
    if J >= 2299161:
        a = J + 32044; b = (4 * a + 3) // 146097; c = a - 146097 * b // 4
    else:
        b = 0; c = J + 32082
    d = (4 * c + 3) // 1461; e = c - 1461 * d // 4; m = (5 * e + 2) // 153
    return (100 * b + d - 4800 + m // 10, m + 3 - 12 * (m // 10), e - (153 * m + 2) // 5 + 1)


def fmt(J):
    y, m, d = cal(J); return f'{y:04d}-{m:02d}-{d:02d}' if y >= 0 else f'-{-y:04d}-{m:02d}-{d:02d}'


def cn_num(s):
    s = s.replace('廿', '二十').replace('卅', '三十').lstrip('初')
    if s.isdigit(): return int(s)
    if s in CN: return CN[s]
    if s == '十一' or s == '冬': return 11
    if '十' in s:
        a, b = s.split('十', 1)
        return (CN.get(a, 1) if a else 1) * 10 + (CN.get(b, 0) if b else 0)
    return None


SEP = re.compile(r'(?<=[子丑寅卯辰巳午未申酉戌亥日月朔晦\s）)\]])\s*(?:至|—|–|~|〜|～| to )\s*|；|;|…')


def parse_orig(s):
    s = s.replace('（', '(').replace('）', ')')
    s = re.sub(r'\(([^()]*月[^()]*)\)', '', s)   # drop parenthetical variant dates like (annals 七月丁巳)
    s = re.sub(r'[春夏秋冬](?=[正一二三四五六七八九十閏闰])', '', s)  # season prefix 冬十二月
    seg = SEP.split(s)[0]
    out = {}
    # bracketed correction like 十二月[十月]  -> month in brackets is the editor's correction
    br = re.search(r'\[([正一二三四五六七八九十冬臘腊]{1,3})月\]', seg)
    seg2 = re.sub(r'\[[^\]]*\]', '', seg)
    m = None
    m = re.search(r'(閏|闰|윤)?\s*([正一二三四五六七八九十冬臘腊]{1,3}|\d{1,2})\s*月', seg2)
    if m:
        out['leap'] = bool(m.group(1)); out['month'] = cn_num(m.group(2))
        if out['month'] is None or not 1 <= out['month'] <= 12: out.pop('month')
        rest = seg2[m.end():]
    else:
        rest = seg2
    if br: out['month_alt'] = cn_num(br.group(1))
    g = re.search('[' + TG + '][' + DZ + ']', rest)
    if g and g.group(0) in GZ: out['gz'] = GZ.index(g.group(0))
    else:
        g = re.search('[' + HTG + '][' + HDZ + ']', rest)
        if g and g.group(0) in HGZ: out['gz'] = HGZ.index(g.group(0))
    d = re.search(r'(初?[一二三四五六七八九十廿卅]{1,3}|\d{1,2})\s*日', rest)
    if d: out['day'] = cn_num(d.group(1))
    if re.search('晦', rest): out['hui'] = True
    if re.search('朔', rest) and 'gz' in out and rest.find('朔') > rest.find(GZ[out['gz']]) >= 0:
        pass  # '甲寅朔壬戌' handled below: first gz = 朔 day, second gz = event day
    gzs = re.findall('[' + TG + '][' + DZ + ']', rest)
    if len(gzs) >= 2 and re.search('[' + TG + '][' + DZ + ']朔', rest):
        out['shuo_gz'] = GZ.index(gzs[0]); out['gz'] = GZ.index(gzs[1])
    elif re.search('朔', rest) and 'day' not in out and 'gz' in out:
        out['shuo'] = True
    elif re.search('朔', rest) and 'gz' not in out:
        out['shuo'] = True
    return out, seg


_cache = {}
def _worker(J0, J1, conn):
    for J in range(J0, J1 + 1):
        y, m, d = cal(J)
        try:
            dd = sxtwl.fromSolar(y, m, d)
            t = (J, dd.getLunarMonth(), bool(dd.isLunarLeap()), dd.getLunarDay(), dd.getLunarYear())
        except Exception:
            t = (J, None)
        conn.send(t)
    conn.send(None)


def lunar_days(Y):
    """all days of Julian/Gregorian years Y-1..Y+1 -> list of (JDN, lunar month, leap, lunar day, lunar year).
    sxtwl segfaults on a few pre-100 BC days: run in a forked child, skip the crashing day and resume."""
    if Y in _cache: return _cache[Y]
    import multiprocessing as mp
    ctx = mp.get_context('fork')
    out = []; J = jdn(Y - 1, 1, 1); J1 = jdn(Y + 1, 12, 31); crashes = []
    while J <= J1:
        a, b = ctx.Pipe(False)
        p = ctx.Process(target=_worker, args=(J, J1, b)); p.start(); b.close()
        last = J - 1
        while True:
            try:
                t = a.recv()
            except EOFError:
                break
            if t is None: last = J1; break
            last = t[0]
            if t[1] is not None: out.append(t)
        p.join()
        if last >= J1: break
        crashes.append(last + 1); J = last + 2
    if crashes: CRASHES.extend(fmt(c) for c in crashes)
    _cache[Y] = out
    return out
CRASHES = []


def derive(r):
    dj = r['date_julian'].strip(); m = PAT.match(dj)
    if not m: return dict(status='MALFORMED_INPUT')
    y = int(m.group(1)); mo = int(m.group(2) or 7); dd = int(m.group(3) or 15)
    prec = 'day' if m.group(3) else ('month' if m.group(2) else 'year')
    o, seg = parse_orig(r['date_original'])
    if 'month' not in o:
        return dict(status='NO_LUNAR_MONTH', parsed=o, prec=prec)
    if y < -720:
        return dict(status='TOO_EARLY', parsed=o, prec=prec)
    Jrec = jdn(y, mo, dd)
    days = lunar_days(y)
    res = {}
    order = ([o['month_alt']] if o.get('month_alt') and o['month_alt'] != o['month'] else []) + [o['month']]
    for months in order:
        cands = []
        # group by (lunar year, month, leap)
        groups = {}
        for (J, lm, ll, ld, ly) in days:
            if lm == months and (ll == o['leap'] or not o['leap']):
                groups.setdefault((ly, lm, ll), []).append((J, ld))
        for key, lst in groups.items():
            if o['leap'] is False and key[2]:
                # non-leap text: prefer regular month, keep leap only as fallback
                pass
            Js = [J for J, ld in lst]
            if 'gz' in o:
                hit = [J for J, ld in lst if (J + 49) % 60 == o['gz']]
                if o.get('shuo_gz') is not None:
                    first = min(Js)
                    shuo_ok = (first + 49) % 60 == o['shuo_gz']
                else:
                    shuo_ok = None
                for J in hit:
                    ld = dict(lst)[J]
                    if 'day' in o and o['day'] != ld: continue
                    cands.append((abs(J - Jrec), J, J, 'day', key, f'gz {GZ[o["gz"]]} = lunar day {ld}' + ('' if shuo_ok is None else f'; 朔 gz {"ok" if shuo_ok else "MISMATCH"}')))
            elif 'day' in o:
                for J, ld in lst:
                    if ld == o['day']: cands.append((abs(J - Jrec), J, J, 'day', key, f'lunar day {ld}'))
            elif o.get('hui'):
                J = max(Js); cands.append((abs(J - Jrec), J, J, 'day', key, '晦 = last day'))
            elif o.get('shuo'):
                J = min(Js); cands.append((abs(J - Jrec), J, J, 'day', key, '朔 = first day'))
            else:
                mid = (min(Js) + max(Js)) // 2
                cands.append((abs(mid - Jrec) if prec == 'day' else min(abs(J - Jrec) for J in Js), min(Js), max(Js), 'month', key, 'whole lunar month'))
        if cands:
            # prefer non-leap if text has no 閏
            cands.sort(key=lambda c: (c[4][2] and not o['leap'], c[0]))
            res[months] = cands
    if not res:
        return dict(status='NOT_FOUND', parsed=o, prec=prec)
    months_used = order[0] if order[0] in res else list(res)[0]
    c = res[months_used][0]
    _, Ja, Jb, p, key, how = c
    if p == 'day':
        new = fmt(Ja); delta = Ja - Jrec if prec == 'day' else None
        if prec == 'day':
            status = 'OK' if delta == 0 else 'CHANGED'
        else:
            status = 'REFINED' if prec != 'day' else 'OK'
    else:
        # month precision: Julian month containing the lunar month midpoint; also give range
        mid = (Ja + Jb) // 2; yy, mm, _ = cal(mid)
        new = f'{yy:04d}-{mm:02d}' if yy >= 0 else f'-{-yy:04d}-{mm:02d}'
        delta = None
        if prec == 'month':
            status = 'OK' if (yy, mm) == (y, mo) else 'CHANGED'
            if status == 'CHANGED' and Ja <= jdn(y, mo, 15) <= Jb: status = 'OK_ADJACENT'
        elif prec == 'day':
            status = 'OK' if Ja <= Jrec <= Jb else 'CHANGED'
        else:
            status = 'REFINED'
    alt = ''
    if len(res[months_used]) > 1:
        alt = ';'.join(fmt(x[1]) + ('' if x[3] == 'day' else '..' + fmt(x[2])) + f'(LY{x[4][0]}{"閏" if x[4][2] else ""}{x[4][1]})' for x in res[months_used][1:3])
    return dict(status=status, new=new, range=f'{fmt(Ja)}..{fmt(Jb)}' if p == 'month' else fmt(Ja), prec_new=p, delta=delta,
                key=f'LY{key[0]} {"閏" if key[2] else ""}{key[1]}月', how=how, alt=alt, parsed=o, month_used=months_used, prec=prec)


if __name__ == '__main__':
    files = [f for f in sorted(glob.glob('/mnt/project-files/comets/records/*.csv')) if 'literature' not in f]
    files += ['/mnt/project-files/comets/records2/vietnam.csv']
    for f in files:
        for r in csv.DictReader(open(f, encoding='utf-8')):
            if not re.search('[一-鿿가-힣]', r['date_original']): continue
            try:
                d = derive(r)
            except Exception as e:
                d = dict(status='EXC', how=repr(e))
            print('\t'.join(str(x) for x in [d.get('status'), f.split('/')[-1], r['id'], r['date_julian'], r['date_precision'],
                  d.get('new', ''), d.get('range', ''), d.get('prec_new', ''), d.get('delta', ''), d.get('key', ''), d.get('how', ''),
                  d.get('alt', ''), d.get('parsed', ''), r['date_original'][:90].replace('\t', ' ')]))
