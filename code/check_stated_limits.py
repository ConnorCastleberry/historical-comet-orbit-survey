"""Re-scan of six STRONG events with the default limits stated in Sec. 3 (m < 4, 3-deg slops) versus the era-run limits (Sec. 3, Appendix A). Written by the referee check of 2026-12-31. Run from the repository root."""
import sys,copy
sys.path.insert(0,'code')
import numpy as np, astro, mansions, match, altitude_pre1500 as A
from match import Observation as Ob, scan
def ra_u(a,b,d):
    j=astro.parse_date(d); lo,_=mansions.mansion_ra_range(a,j); _,hi=mansions.mansion_ra_range(b,j); return (lo,lo+((hi-lo)%360))
CHA=dict(lat=34.3,lon=108.9);LUO=dict(lat=34.7,lon=112.4)
KAI=dict(lat=34.8,lon=114.3);SIL=dict(lat=35.8,lon=129.2);KS=dict(lat=37.97,lon=126.55);DD=dict(lat=39.9,lon=116.4);KOR=dict(lat=37.57,lon=126.98);ENG=dict(lat=55.0,lon=-1.5)
J=lambda ra,dec,r:dict(ra=ra,dec=dec,radius=r,frame='j2000')
t=dict(date_tol_days=.25,date_step=.25)
EV={
'141':('1P/Halley',24,'0141-03-22',5,[Ob('141-03-27',ra_range=ra_u('室','壁','141-03-27'),sky='dawn_east',mag_limit=5,**LUO),Ob('141-04-16',mansion='奎',du=1,mag_limit=5,**LUO),Ob('141-04-22',ra_range=ra_u('昴','畢','141-04-22'),sky='dusk',mag_limit=5,**LUO),Ob('141-04-23',mansion='井',mag_limit=5,**LUO),Ob('141-05-05',asterism='軒轅',date_tol_days=10,date_step=2,asterism_slop=6,mag_limit=5,**LUO)]),
'676':('C/1743 X1 (Great comet, de Cheseaux)',3,'0676-10-15',4,[Ob('676-08-20',sky='dawn_east',date_tol_days=10,date_step=2,mag_limit=4.5,lat=45.5,lon=9.5),Ob('676-08-20',asterism='北河',date_tol_days=12,date_step=2,mag_limit=4.5,**SIL),Ob('676-09-04',mansion='井',mag_limit=4.5,**CHA),Ob('676-09-25',asterism='三台',date_tol_days=20,date_step=2,mag_limit=4.5,**CHA),Ob('676-10-15',sky='dawn',date_tol_days=25,date_step=5,mag_limit=4.5,**ENG)]),
'1066':('1P/Halley',12,'1066-03-22',4,[Ob('1066-04-02',mansion='室',sky='dawn_east',**KAI),Ob('1066-04-24',mansion='昴',sky='dusk_west',**KAI),Ob('1066-04-25',mansion='畢',sky='dusk',**KAI),Ob('1066-04-24',sky='dusk_west',lat=51.5,lon=-1),Ob('1066-06-07',mansion='張',date_tol_days=2,mag_limit=6,**KAI)]),
'1301':('1P/Halley',9,'1301-10-24',4,[Ob('1301-09-14',asterism='北斗',mag_limit=5,**KS),Ob('1301-09-16',mansion='井',du=24.4,mag_limit=5,**DD),Ob('1301-09-18',asterism='北斗',mag_limit=5,**KS),Ob('1301-10-01',asterism='天市垣',date_tol_days=3,mag_limit=5,**KS),Ob('1301-10-09',asterism='天市垣',mag_limit=5,**KS),Ob('1301-10-31',asterism='天市垣',mag_limit=6.5,**DD)]),
'1366':('55P/Tempel-Tuttle',19,'1366-10-18',5,[Ob('1366-10-25',**J(183.86,57.03,6),mag_limit=5,**t,**DD),Ob('1366-10-26',mansion='尾',du=18.5,mag_limit=5,**t,**DD),Ob('1366-10-27',mansion='女',du=2.5,mag_limit=5,**t,**DD),Ob('1366-10-28',mansion='女',du=9.9,mag_limit=5,**t,**DD),Ob('1366-10-29',mansion='虛',du=.8,mag_limit=5,**t,**DD),Ob('1366-10-26',mansion='房',ra_slop=10,mag_limit=5,**t,**KS)]),
'1607':('1P/Halley',5,'1607-10-24',5,[Ob('1607-09-14',asterism='三台',asterism_slop=12,date_tol_days=7,mag_limit=99,**KOR),Ob('1607-09-21',mansion='井',mag_limit=99,**DD),Ob('1607-09-29',sky='dusk_west',mag_limit=99,**KOR),Ob('1607-10-04',local_hour=20,**J(240,5,16),mag_limit=99,**KOR),Ob('1607-10-12',mansion='房',du=5,du_tol=6,mag_limit=99,**DD),Ob('1607-10-24',local_hour=20,**J(240,5,16),mag_limit=99,**KOR),Ob('1607-10-26',sky='dawn_east',mag_limit=99,**DD)])}
R=A.load_returns()
try: PER=A.periodic_passages()
except Exception as e: PER={}; print(e)
import csv
ELS={}
def el(c,n,T):
    r=A.elements_for(c,n,T,R,PER); return r
for k,(c,n,T0,mn,obs) in EV.items():
    j=astro.parse_date(T0); y=int(T0[:4])
    try: E=el(c,n,j)
    except Exception as e: print(k,'elements',repr(e)); continue
    if k=='141': print('elements_for returns',E)
    d=E[0] if isinstance(E,tuple) else E
    for name,f in (('era-run limits',None),('m<4 only',dict(mag_limit=4.)),('3-deg slops only',dict(asterism_slop=3.,ra_slop=3.)),('both, as stated',dict(asterism_slop=3.,ra_slop=3.,mag_limit=4.))):
        o2=[]
        for o in obs:
            o=copy.copy(o)
            for a,b in (f or {}).items(): setattr(o,a,min(getattr(o,a),b))
            o2.append(o)
        TT=np.arange(j-60,j+60,.25); per=[match.evaluate_obs_with_date_tol(d,o,TT) for o in o2]; ok=np.array([p['ok'] for p in per]); s=ok.sum(0); b=int(np.argmax(s)); ok_rng=(s>=mn).sum()*.25
        print(k,name,'max satisfied',s.max(),'/',len(obs),'min',mn,'days at min count',ok_rng,'which',ok[:,b].astype(int).tolist(),'T',astro.fmt_jd(TT[b]))
