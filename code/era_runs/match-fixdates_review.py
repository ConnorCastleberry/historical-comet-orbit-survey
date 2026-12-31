"""match-fixdates: diagnose rows flagged CHANGED / NOT_FOUND / REFINED by match-fixdates_derive.py.
For each flagged row: ganzhi of the recorded date_julian (rule (JDN+49)%60), the lunar month (sxtwl) of the
recorded date, the span of the text's lunar month in the record's lunar year, and where the text ganzhi falls
(+-2 lunar months). Output TSV to stdout. Usage: python3 match-fixdates_review.py /tmp/fd/derive.tsv
"""
import sys, csv, re, glob
sys.path.insert(0, '/mnt/project-files/comets/matches/code')
import importlib.util
spec = importlib.util.spec_from_file_location('fd', '/mnt/project-files/comets/matches/code/match-fixdates_derive.py')
fd = importlib.util.module_from_spec(spec); spec.loader.exec_module(fd)
import sxtwl
rows = {}
for f in [f for f in glob.glob('/mnt/project-files/comets/records/*.csv') if 'literature' not in f] + ['/mnt/project-files/comets/records2/vietnam.csv']:
    for r in csv.DictReader(open(f, encoding='utf-8')): rows[r['id']] = r
for line in open(sys.argv[1], encoding='utf-8'):
    t = line.rstrip('\n').split('\t')
    if t[0] not in ('CHANGED', 'NOT_FOUND', 'REFINED'): continue
    r = rows[t[2]]; o, seg = fd.parse_orig(r['date_original'])
    m = fd.PAT.match(r['date_julian'].strip()); y = int(m.group(1)); mo = int(m.group(2) or 7); dd = int(m.group(3) or 15)
    J = fd.jdn(y, mo, dd); info = []
    if m.group(3):
        info.append(f'rec gz {fd.GZ[(J+49)%60]}')
    days = fd.lunar_days(y)
    lm = {d[0]: d for d in days}
    if J in lm: info.append(f'rec lunar LY{lm[J][4]} {"閏" if lm[J][2] else ""}{lm[J][1]}/{lm[J][3]}')
    if 'gz' in o:
        hits = [d for d in days if (d[0]+49) % 60 == o['gz'] and abs(d[0]-J) < 120]
        info.append('text gz ' + fd.GZ[o['gz']] + ' at ' + ', '.join(f'{fd.fmt(d[0])}=LY{d[4]}{"閏" if d[2] else ""}{d[1]}/{d[3]}' for d in hits))
    if 'month' in o:
        sp = [d[0] for d in days if d[1] == o['month'] and not d[2] and abs(d[0]-J) < 200]
        if sp: info.append(f'text month {o["month"]} nearest span {fd.fmt(min(sp))}..{fd.fmt(max(sp))}')
        lp = [d[0] for d in days if d[1] == o['month'] and d[2] and abs(d[0]-J) < 200]
        if lp: info.append(f'leap {o["month"]} span {fd.fmt(min(lp))}..{fd.fmt(max(lp))}')
    print('\t'.join([t[0], t[2], r['date_julian'], r['date_precision'], r['date_original'][:60], ' | '.join(info)]))
