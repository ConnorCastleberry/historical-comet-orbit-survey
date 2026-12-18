"""Figures and tables for the Icarus paper. Run from the repository root: python3 -I code/make_figures.py"""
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
order=["STRONG","PLAUSIBLE","WEAK","NO FIT","REJECTED","NOT TESTED"]
bins=[-2000,-100,300,700,1000,1200,1400,1600,1900]
labs=["<100 BC","100 BC-300","300-700","700-1000","1000-1200","1200-1400","1400-1600",">1600"]
d["era"]=pd.cut(d["Year (number)"],bins,labels=labs)
t=pd.crosstab(d["era"],d["sc"]).reindex(columns=order,fill_value=0); t["total"]=t.sum(axis=1)
t.loc["all"]=t.sum(); t.to_csv(TAB+"table_grades_by_era.csv")
print(d["sc"].value_counts()); print(t)
cols={"STRONG":"#1b7837","PLAUSIBLE":"#7fbf7b","WEAK":"#f4a582","NO FIT":"#999999","REJECTED":"#b2182b","NOT TESTED":"#d9d9d9"}
fig,ax=plt.subplots(figsize=(7,3.6)); b=np.zeros(len(labs))
for c in order:
    v=t.loc[labs,c].values; ax.bar(labs,v,bottom=b,color=cols[c],label=c); b+=v
ax.set_ylabel("records"); ax.set_xlabel("year of record"); plt.xticks(rotation=30,ha="right"); ax.legend(fontsize=7,ncol=2,frameon=False)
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
fig,ax=plt.subplots(figsize=(6,3.4))
for n,c in [(1,"#d6604d"),(2,"#f4a582"),(3,"#4393c3")]:
    ax.hist(k[k.tot==n].k,bins=np.arange(0.5,50.5,2),alpha=.7,color=c,label=f"{n} observation{'s' if n>1 else ''} (N={int((k.tot==n).sum())} events)")
ax.set_xlabel("number of catalogued comets that fit the event fully"); ax.set_ylabel("events"); ax.legend(frameon=False,fontsize=8)
plt.tight_layout(); plt.savefig(OUT+"fig2_lookelsewhere.png",dpi=300); plt.close()
# graded findings table
f=x.parse("Findings")[["ID","Event/date","Comet","Verdict","New or previously published (with reference)"]]
f.columns=["ID","Event / date","Comet","Verdict","Status"]
m=f["ID"]=="F20"
f.loc[m,["Comet","Verdict","Status"]]=["duplicate of SN 1181 (misfiled under Shaoxing 8)","reclassified (not a new object)","Corrected after review: Wenxian tongkao account is SN 1181 (see Schaefer 2023; master rows M01221/22)"]
f.to_csv(TAB+"table_graded_outcomes.csv",index=False)
ev=x.parse("Events"); ev["sc"]=ev["Strict classification"].fillna("NOT TESTED").str.split(" ").str[0]
print(ev["sc"].value_counts())
