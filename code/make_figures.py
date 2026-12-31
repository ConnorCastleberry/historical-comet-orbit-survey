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
# reviewed exceptions (code/grades.py: REVIEW_EXCEPTIONS): 1106 (E0431) STRONG -> PLAUSIBLE
from grades import apply_review_exceptions, REVIEW_EXCEPTIONS
d["sc"]=apply_review_exceptions(d["Event ID"].tolist(),d["sc"].tolist())
print("review exceptions:",REVIEW_EXCEPTIONS)
# Revision 10 (decision 2026-12-31): the paper's grade is the rule grade (code/grades.py: rule_grades, with the
# positional counts, the altitude credit and the published-orbit contradictions).  The grade after expert review
# is kept as a note (column review_grade).  Non-comet reclassifications (SN 1604, SN 1181 duplicate) are data
# corrections and stay REJECTED.
from grades import rule_grades
RREC,REV=rule_grades()
d["review_grade"]=d["sc"]
nc=(d["Strict classification"]=="NOT A COMET (SN 1604)")|(d["Master ID"]=="M01166")
d["sc"]=d["Master ID"].map(RREC).fillna("NOT TESTED")
d.loc[nc,"sc"]="REJECTED"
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
# One observation set per event and one count per physical comet (revisions 7-8):
# * every event is counted once, with ONE encoding (one match sub-event): an event matched under several
#   encodings (sub-events of an era run, or a re-dated encoding in match-fixdates.csv) uses the re-dated
#   encoding if there is one (its dates supersede the original ones), otherwise the encoding with the most
#   observations; remaining ties go to the encoding covering the most records, then to the first in
#   (match file, match event id) order.  Fits are never pooled across encodings;
# * the count is the number of distinct physical comets fitting that encoding completely: several returns of
#   one comet, its "[historic]" orbit and the fragments of one split comet (C/1882 R1-A..D, C/1965 S1-A/B)
#   count once.  Events without any complete fit are not in the table (as before).
EV="Event ID (master)"
ca["fd"]=ca["Matches file"].eq("match-fixdates.csv")
ca["phys"]=(ca["Candidate comet"].astype(str).str.split(" (",regex=False).str[0].str.split(" [",regex=False).str[0]
            .str.strip().str.replace(r"-[A-Z]$","",regex=True))
ca["sub"]=ca["Matches file"].astype(str)+" "+ca["Match event id"].astype(str)
ca["nrec"]=ca["Record ids"].astype(str).str.split(",").apply(len)
enc=(ca.groupby([EV,"sub"]).agg(fd=("fd","first"),tot=("tot","max"),nrec=("nrec","max")).reset_index()
     .sort_values([EV,"fd","tot","nrec","sub"],ascending=[True,False,False,False,True]))
chosen=enc.drop_duplicates(EV)
ties=enc.merge(chosen[[EV,"fd","tot"]],on=[EV,"fd","tot"]).groupby(EV)["sub"].nunique()
print("events with several encodings:",int((enc.groupby(EV).size()>1).sum()),"; with a tie at the chosen size:",int((ties>1).sum()))
sel=ca.merge(chosen[[EV,"sub"]],on=[EV,"sub"])
full=sel[(sel.ok>=sel.tot)&(sel.tot>0)]
k=full.groupby([EV,"tot"])["phys"].nunique().reset_index(name="k")
assert not k[EV].duplicated().any()
chosen.to_csv(TAB+"table_lookelsewhere_encodings.csv",index=False)
k_rows=full.groupby([EV,"tot"]).size().reset_index(name="k")   # previous definition (rows), for comparison
# Catalogued-M1 count (revision 9): count only comets with a catalogued absolute magnitude M1.  Comets without
# one were scanned with the default M1 = 6, which may make a faint comet bright enough to "fit"; the two counts
# give a plausible range, not strict bounds (default M1 = 6 is not the faintest possible value).
_el=pd.concat([pd.read_csv(R+"elements.csv"),pd.read_csv(R+"elements_historic.csv")])
_el["b"]=_el["name"].str.split(" (",regex=False).str[0].str.strip()
_hasm1=set(_el.loc[_el["M1"].notna(),"b"])
full=full.assign(hasM1=full["Candidate comet"].astype(str).str.split(" (",regex=False).str[0].str.split(" [",regex=False).str[0].str.strip().isin(_hasm1))
k_m1=full[full.hasM1].groupby([EV,"tot"])["phys"].nunique().reindex(pd.MultiIndex.from_frame(k[[EV,"tot"]]),fill_value=0).reset_index(name="k")
rows=[]
for n in [1,2,3,4,5]:
    s=k[k.tot==n].k; s0=k_rows[k_rows.tot==n].k; sm=k_m1[k_m1.tot==n].k
    if len(s): rows.append(dict(n_obs=n,events=len(s),median_comets=s.median(),mean_comets=round(s.mean(),1),events_unique_fit=int((s==1).sum()),
                                median_catM1=sm.median(),mean_catM1=round(sm.mean(),1),events_unique_catM1=int((sm==1).sum()),events_none_catM1=int((sm==0).sum()),
                                rows_median=s0.median(),rows_unique=int((s0==1).sum())))
le=pd.DataFrame(rows); le.to_csv(TAB+"table_lookelsewhere.csv",index=False); print(le)
s1=sel[(sel.tot==1)&(sel.ok==1)]
pe=s1.groupby("phys")[EV].nunique().sort_values(ascending=False)
pe.head(15).to_csv(TAB+"table_promiscuous_comets.csv")
print("single-position fit rows",len(s1),"events",s1[EV].nunique(),"comet-event pairs",len(s1.drop_duplicates([EV,"phys"])))
print(pe.head(5)); print("window fraction of single-position fit rows: median %.3g p90 %.3g" % (s1["Window fraction"].median(), s1["Window fraction"].quantile(0.9)))
fig,axs=plt.subplots(3,1,figsize=(6,5),sharex=True)
kmax=int(k.k.max())
for ax,(n,c) in zip(axs,[(1,"#b2182b"),(2,"#ef8a62"),(3,"#2166ac")]):
    v=k[k.tot==n].k
    ax.hist(v,bins=np.arange(0.5,kmax+1.5,1),color=c)
    ax.axvline(v.median(),color="k",lw=0.8,ls="--")
    ax.text(0.98,0.85,f"{n} observation{'s' if n>1 else ''} per event: {len(v)} events, median {v.median():g} comets",transform=ax.transAxes,ha="right",fontsize=8)
    ax.set_ylabel("Events")
axs[-1].set_xlabel("Number of distinct catalogued comets that fit the event completely")
plt.tight_layout(); plt.savefig(OUT+"fig2_lookelsewhere.png",dpi=300); plt.close()
# graded findings table
f=x.parse("Findings")[["ID","Event/date","Comet","Verdict","New or previously published (with reference)"]]
f.columns=["ID","Event / date","Comet","Verdict","Status"]
m=f["ID"]=="F20"
f.loc[m,["Comet","Verdict","Status"]]=["duplicate of SN 1181 (misfiled under Shaoxing 8)","reclassified (not a new object)","Corrected after review: Wenxian tongkao account is SN 1181 (see Schaefer 2023; master rows M01221/22)"]
# uniform altitude rule (code/grades.py): F07 (E0113, AD 149) passes it over its fitted T range and keeps the
# review verdict; F08 (E0054, 110 BC) is kept weak (Santai untested on the catalogued-date encoding)
f.loc[f["ID"]=="F08","Verdict"]="weak (plausible on review; dark-sky altitude rule)"
ev=x.parse("Events"); ev["sc"]=ev["Strict classification"].fillna("NOT TESTED").str.split(" ").str[0].replace({"NO":"NO FIT","NOT":"NOT TESTED"})
ev.loc[ev["Event ID"].isin(DOWN)&(ev["sc"]=="PLAUSIBLE"),"sc"]="WEAK"
ev["sc"]=apply_review_exceptions(ev["Event ID"].tolist(),ev["sc"].tolist())
print("review grades (notes):",ev["sc"].value_counts().to_dict())
# rule grade (mechanical rule of Section 4 + altitude rule, no review verdicts) next to the published (reviewed) grade
ev["rule_grade"]=ev["Event ID"].map(REV).fillna("NOT TESTED")
ev["grade"]=ev["rule_grade"]
_ncev=set(d.loc[nc,"Event ID"])-set(d.loc[~nc,"Event ID"])   # events consisting only of non-comet records (SN 1604)
ev.loc[ev["Event ID"].isin(_ncev),"grade"]="REJECTED"; print("non-comet events:",sorted(_ncev))
print("event grades (paper = rule):",ev["grade"].value_counts().to_dict())
ev[["Event ID","First year (number)","grade","rule_grade","sc"]].rename(columns={"sc":"reviewed_grade"}).to_csv(TAB+"event_grades.csv",index=False)
print("events, reviewed (rows) vs rule (columns):"); print(pd.crosstab(ev["sc"],ev["rule_grade"]))
print("records, review note (rows) vs paper grade (columns):"); print(pd.crosstab(d["review_grade"],d["sc"]))
pd.crosstab(d["review_grade"],d["sc"]).to_csv(TAB+"table_rule_vs_reviewed_records.csv")
gmap=dict(zip(ev["Event ID"],ev["sc"]))
def grades_of(ids,mp):
    out=[mp.get(e.strip(),"NOT TESTED") for e in str(ids).split(",") if e.strip().startswith("E")]
    return "; ".join(dict.fromkeys(o for o in out if o))
fx=x.parse("Findings")[["ID","Master event IDs"]]
f=f.merge(fx,on="ID",how="left")
f["Grade (event)"]=f["Master event IDs"].apply(lambda s: grades_of(s,REV))
f["Review note grade (event)"]=f["Master event IDs"].apply(lambda s: grades_of(s,gmap))
f.to_csv(TAB+"table_graded_outcomes.csv",index=False)

# Fig. 3: placebo (false-alarm) calibration, written by code/placebo_null.py
ps=TAB+"placebo_summary.csv"
if os.path.exists(ps):
    p=pd.read_csv(ps); p=p[p.n_obs!="all >=3"]
    xs=np.arange(len(p)); wdt=0.2
    fig,ax=plt.subplots(figsize=(6.4,3.4))
    real=(p.real_plaus/p.events).values
    sets=[("n1","randomised positions (N1)","#bababa"),("n3","rotated tracks (N3)","#2166ac"),("n5","Sun-relative shifts (N5)","#d6604d")]
    sets=[x for x in sets if x[0]+"_plaus" in p.columns]
    for j,(nn,lab,c) in enumerate(sets):
        y=p[nn+"_plaus"].values; lo=p[nn+"_plaus_lo"].values; hi=p[nn+"_plaus_hi"].values
        ax.bar(xs+(j-len(sets)/2)*wdt,y,wdt,color=c,label=f"chance rate, {lab}",yerr=[y-lo,hi-y],capsize=2)
    # sampling uncertainty of the real fractions (Wilson 1-sigma interval; 7, 10 and 1 events)
    def _wil(k,n,z=1.0):
        ph=k/n; d=1+z*z/n; c=(ph+z*z/(2*n))/d; h=z*np.sqrt(ph*(1-ph)/n+z*z/(4*n*n))/d; return c-h,c+h
    rl,rh=zip(*[_wil(k,n) for k,n in zip(p.real_plaus,p.events)])
    ax.bar(xs+(len(sets)/2)*wdt,real,wdt,color="#1b7837",label="fraction of real events",
           yerr=[real-np.array(rl),np.array(rh)-real],capsize=2)
    ax.set_xticks(xs); ax.set_xticklabels([f"{a} ({b} events)" for a,b in zip(p.n_obs,p.events)])
    ax.set_xlabel("Positional observations per event"); ax.set_ylabel("Fraction of events with a\nPLAUSIBLE-level fit")
    ax.legend(frameon=False,fontsize=7); plt.tight_layout(); plt.savefig(OUT+"fig3_placebo.png",dpi=300); plt.close()
