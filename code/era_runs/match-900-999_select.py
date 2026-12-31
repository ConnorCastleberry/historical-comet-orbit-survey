import csv,glob,sys,re
rows=[]
for f in sorted(glob.glob('/mnt/project-files/comets/records/*.csv')+glob.glob('/mnt/project-files/comets/records2/*.csv')):
    if 'literature_' in f: continue
    try:
        for r in csv.DictReader(open(f,encoding='utf-8')):
            d=(r.get('date_julian') or '').strip()
            m=re.match(r'^(-?\d+)',d)
            if not m: continue
            y=int(m.group(1))
            if 900<=y<=999: rows.append(r)
    except Exception as e: print('ERR',f,e,file=sys.stderr)
rows.sort(key=lambda r:r['date_julian'])
for r in rows:
    print('|'.join([r['id'],r['date_julian'],r['date_precision'],r['end_date_julian'] or '',r['duration_days'] or '',r['culture'],r['term'],r['position_text'][:80],r['asterism_or_mansion'],r['asterism_pinyin_or_name'],r['position_note'][:60],r['motion'][:50],r['tail'][:40],r['known_identification'],r['confidence']]))
print(len(rows),file=sys.stderr)
