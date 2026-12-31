import csv, glob, sys, json
rows=[]
files=[f for f in sorted(glob.glob('/mnt/project-files/comets/records/*.csv')) if 'literature_' not in f]+sorted(glob.glob('/mnt/project-files/comets/records2/*.csv'))
for f in files:
    try:
        for r in csv.DictReader(open(f,encoding='utf-8')):
            d=(r.get('date_julian') or '').strip()
            try: y=int(d.split('-')[0]) if not d.startswith('-') else -1
            except: continue
            if 500<=y<=699:
                r['_file']=f.split('/')[-1]; rows.append(r)
    except Exception as e: print('ERR',f,e,file=sys.stderr)
rows.sort(key=lambda r:r['date_julian'])
json.dump(rows,open('/tmp/m500_rows.json','w'),ensure_ascii=False)
for r in rows:
    print('|'.join([r['id'],r['culture'],r['date_julian'],r['date_precision'],r.get('end_date_julian',''),r.get('duration_days',''),r['position_text'][:50],r['asterism_or_mansion'],r['motion'][:30],r['tail'][:30],r['term'],r['known_identification'],r['confidence']]))
print(len(rows),file=sys.stderr)
