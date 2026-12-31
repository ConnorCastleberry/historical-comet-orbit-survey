"""Effect of dropping match rows with peak magnitude fainter than 4 (Sec. 3). Written by the referee check of 2026-12-31. Run from the repository root."""
import sys,os
sys.path.insert(0,'code'); import grades as G, collections
R0,E0=G.rule_grades(); orig=G.load_match_rows
def num(x):
    try:return float(x)
    except:return None
def bad(m): 
    if m['classification']=='UNMATCHED' or not m.get('comet'): return False
    v=num(m.get('peak_mag')); return v is not None and v>4
rows=orig(); key=[k for k in rows[0] if 'mag' in k.lower()]; print(key)
K=key[0]
def bad(m):
    v=num(m.get(K)); return bool(m.get('comet')) and m['classification']!='UNMATCHED' and v is not None and v>4
drop=[m for m in rows if bad(m)]
print('dropped',len(drop),collections.Counter(m['classification'] for m in drop))
G.load_match_rows=lambda root=G.ROOT:[m for m in rows if not bad(m)]
R1,E1=G.rule_grades()
c=lambda E:collections.Counter(E.values())
print(c(E0));print(c(E1),'missing',len(set(E0)-set(E1)))
print([(e,E0[e],E1.get(e)) for e in E0 if E0[e]!=E1.get(e) and E0[e] in('STRONG','PLAUSIBLE') or E1.get(e) in('STRONG','PLAUSIBLE') and E0[e]!=E1[e]])
# rivals per encoding with / without
import pandas as pd
ch=pd.read_csv('data/derived/table_lookelsewhere_encodings.csv')
import re
def phys(s): return re.sub(r'-[A-Z]$','',re.split(r' [\(\[]',s)[0].strip())
def cnt(rs):
    d=collections.defaultdict(set)
    for m in rs:
        if m['classification']!='UNMATCHED' and m.get('comet') and (num(m['n_obs_total']) or 0)>0 and (num(m['n_obs_ok']) or 0)>=num(m['n_obs_total']): d[m['_file']+' '+m['event_id']].add(phys(m['comet']))
    return d
a=cnt(rows); b=cnt(G.load_match_rows())
ch['a']=ch['sub'].map(lambda s:len(a.get(s,())));ch['b']=ch['sub'].map(lambda s:len(b.get(s,())))
x=ch[ch.a>0]
for n in (1,2,3,4,5): 
    y=x[x.tot==n]; print(n,len(y),'all median',y.a.median(),'; m<=4 median',y.b.median(),'; now zero',(y.b==0).sum())
print('all',len(x),x.a.median(),x.b.median())
