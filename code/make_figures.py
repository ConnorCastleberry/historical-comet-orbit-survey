"""Figures and tables for the Icarus paper. Run from the repository root: python3 code/make_figures.py
(after code/altitude_pre1500.py, whose output sets the altitude downgrades; see code/grades.py)"""
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R=ROOT+"/data/"; OUT=ROOT+"/figures/"; TAB=ROOT+"/data/derived/"; os.makedirs(TAB,exist_ok=True); os.makedirs(OUT,exist_ok=True)
d=pd.read_csv(R+"comet_records_master.csv"); x=pd.ExcelFile(R+"comet_records_master.xlsx")
d["sc"]=d["Strict classification"].str.split(" ").str[0]
d["sc"]=d["sc"].replace({"NO":"NO FIT","NOT":"NOT TESTED"})
d.loc[d["Strict classification"]=="NOT A COMET (SN 1604)","sc"]="REJECTED"
# Review-1 correction: M01166 (deep-encyclopedias-422, "1138 guest star") is SN 1181 misfiled; reclassify
d.loc[d["Master ID"]=="M01166","sc"]="REJECTED"
# Uniform dark-sky altitude rule before 1501 (code/grades.py): PLAUSIBLE records of events whose graded fit fails -> WEAK
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from grades import altitude_downgrades
DOWN=altitude_downgrades(); md=d["Event ID"].isin(DOWN)&(d["sc"]=="PLAUSIBLE")
print("altitude rule: events",DOWN,"records PLAUSIBLE -> WEAK:",int(md.sum())); d.loc[md,"sc"]="WEAK"
order=["STRONG","PLAUSIBLE","WEAK","NO FIT","REJECTED","NOT TESTED"]
bins=[-2000,-100,300,700,1000,1200,1400,1600,1900]
labs=["before 100 BC","100 BC-AD 300","300-700","700-1000","1000-1200","1200-1400","1400-1600","after 1600"]
d["era"]=pd.cut(d["Year (number)"],bins,labels=labs)
t=pd.crosstab(d["era"],d["sc"]).reindex(columns=order,fill_value=0); t["total"]=t.sum(axis=1)
t.loc["all"]=t.sum(); t.to_csv(TAB+"table_grades_by_era.csv")
print(d["sc"].value_counts()); print(t)
cols={"STRONG":"#1b7837","PLAUSIBLE":"#7fbf7b","WEAK":"#f4a582","NO FIT":"#999999","REJECTED":"#b2182b","NOT TESTED":"#d9d9d9"}
fig,ax=plt.subplots(figsize=(7,3.6)); b=np.zeros(len(labs))
for c in order:
    v=t.loc[labs,c].values; ax.bar(labs,v,bottom=b,color=cols[c],label=c); b+=v
ax.set_ylabel("Number of records"); ax.set_xlabel("Period of record (years AD; BC where stated)"); plt.xticks(rotation=30,ha="right"); ax.legend(fontsize=7,ncol=2,frameon=False,title="Strict grade",title_fontsize=7)
plt.tight_layout(); plt.savefig(OUT+"fig1_grades_by_era.png",dpi=300); plt.close()
# look-elsewhere
ca=x.parse("Candidates"); ca=ca[ca["Classification"]!="UNMATCHED"].copy()
def pr(s):
    s=str(s)
    if "/" in s: a,b=s.split("/"); return float(a),float(b)
    return np.nan,np.nan
ca[["ok","tot"]]=ca["Obs ok / total"].apply(lambda s: pd.Series(pr(s)))
full=ca[(ca.ok>=ca.tot)&(ca.tot>0)]
k=full.groupby(["Event ID (master)","tot"]).size().reset_index(name="k")
rows=[]
for n in [1,2,3,4,5]:
    s=k[k.tot==n].k
    if len(s): rows.append(dict(n_obs=n,events=len(s),median_comets=s.median(),mean_comets=round(s.mean(),1),events_unique_fit=int((s==1).sum())))
le=pd.DataFrame(rows); le.to_csv(TAB+"table_lookelsewhere.csv",index=False); print(le)
s1=ca[ca["Obs ok / total"].astype(str)=="1/1"]
pe=s1.groupby("Candidate comet")["Event ID (master)"].nunique().sort_values(ascending=False)
pe.head(15).to_csv(TAB+"table_promiscuous_comets.csv"); print(len(s1),s1["Event ID (master)"].nunique(),pe.head(5))
fig,axs=plt.subplots(3,1,figsize=(6,5),sharex=True)
for ax,(n,c) in zip(axs,[(1,"#b2182b"),(2,"#ef8a62"),(3,"#2166ac")]):
    v=k[k.tot==n].k
    ax.hist(v,bins=np.arange(0.5,50.5,1),color=c)
    ax.axvline(v.median(),color="k",lw=0.8,ls="--")
    ax.text(0.98,0.85,f"{n} observation{'s' if n>1 else ''} per event: {len(v)} events, median {v.median():g} comets",transform=ax.transAxes,ha="right",fontsize=8)
    ax.set_ylabel("Events")
axs[-1].set_xlabel("Number of catalogued comets that fit the event completely")
plt.tight_layout(); plt.savefig(OUT+"fig2_lookelsewhere.png",dpi=300); plt.close()
# graded findings table
f=x.parse("Findings")[["ID","Event/date","Comet","Verdict","New or previously published (with reference)"]]
f.columns=["ID","Event / date","Comet","Verdict","Status"]
m=f["ID"]=="F20"
f.loc[m,["Comet","Verdict","Status"]]=["duplicate of SN 1181 (misfiled under Shaoxing 8)","reclassified (not a new object)","Corrected after review: Wenxian tongkao account is SN 1181 (see Schaefer 2023; master rows M01221/22)"]
# uniform altitude rule (code/grades.py): F07 (E0113, AD 149) passes it over its fitted T range and keeps the
# review verdict; F08 (E0054, 110 BC) is kept weak (Santai untested on the catalogued-date encoding)
f.loc[f["ID"]=="F08","Verdict"]="weak (plausible on review; dark-sky altitude rule)"
f.to_csv(TAB+"table_graded_outcomes.csv",index=False)
ev=x.parse("Events"); ev["sc"]=ev["Strict classification"].fillna("NOT TESTED").str.split(" ").str[0]
ev.loc[ev["Event ID"].isin(DOWN)&(ev["sc"]=="PLAUSIBLE"),"sc"]="WEAK"
print(ev["sc"].value_counts())
ev[["Event ID","First year (number)","sc"]].rename(columns={"sc":"grade"}).to_csv(TAB+"event_grades.csv",index=False)

# Fig. 3: placebo (false-alarm) calibration, written by code/placebo_null.py
ps=TAB+"placebo_summary.csv"
if os.path.exists(ps):
    p=pd.read_csv(ps); p=p[p.n_obs!="all >=3"]
    xs=np.arange(len(p)); wdt=0.26
    fig,ax=plt.subplots(figsize=(6,3.4))
    real=(p.real_plaus/p.events).values
    for j,(nn,lab,c) in enumerate([("n1","randomised positions (N1)","#bababa"),("n3","rotated tracks (N3)","#2166ac")]):
        y=p[nn+"_plaus"].values; lo=p[nn+"_plaus_lo"].values; hi=p[nn+"_plaus_hi"].values
        ax.bar(xs+(j-1)*wdt,y,wdt,color=c,label=f"chance rate, {lab}",yerr=[y-lo,hi-y],capsize=2)
    ax.bar(xs+wdt,real,wdt,color="#1b7837",label="fraction of real events")
    ax.set_xticks(xs); ax.set_xticklabels([f"{a} ({b} events)" for a,b in zip(p.n_obs,p.events)])
    ax.set_xlabel("Positional observations per event"); ax.set_ylabel("Fraction of events with a\nPLAUSIBLE-level fit")
    ax.legend(frameon=False,fontsize=7); plt.tight_layout(); plt.savefig(OUT+"fig3_placebo.png",dpi=300); plt.close()
