import os, re, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyArrowPatch, FancyBboxPatch
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import squareform
W="/home/claude/work/"; V="/home/claude/run/output/undesa_valued/"; O=W+"figs/out/"; os.makedirs(O,exist_ok=True)
INK,MUT,GR="#17262b","#52656b","#e2e6e5"; RC={1:"#eda100",2:"#e87ba4",3:"#007a98",4:"#4a3aa7"}; RN={1:"V1 hubs",2:"V2 large and mid-size",3:"V3 small",4:"V4 very small"}
WH,OL,MN="#b84a12","#1f5fa8","#6b7f86"   # White, old formula, other
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#a9b3b3","xtick.color":MUT,"ytick.color":INK,"axes.labelcolor":MUT,"text.color":INK,"axes.titlesize":11.5,"axes.titleweight":"bold","axes.titlelocation":"left"})
def save(f,n): f.savefig(O+n+".png",dpi=170,facecolor="white"); f.savefig(O+n+".pdf",facecolor="white"); plt.close(f)
def T(a,l,t): a.set_title(f"{l}   {t}")
P=[1995,2000,2005,2010,2015,2020]; PL={1995:"1990–95",2000:"1995–2000",2005:"2000–05",2010:"2005–10",2015:"2010–15",2020:"2015–20"}
nodes=pd.read_csv(W+"figs/nodes.csv",keep_default_na=False); ro=pd.read_csv(V+"roles_by_country_period.csv",keep_default_na=False); ro["role"]=pd.to_numeric(ro.role,errors="coerce")
done=[]
def fig(fn):
    try: fn(); done.append(fn.__name__)
    except FileNotFoundError as e: print("skip",fn.__name__,e)

def F01():  # toy
    f=plt.figure(figsize=(12,4.6)); a=f.add_axes([.02,.08,.42,.78]); a.axis("off"); a.set_xlim(0,10); a.set_ylim(0,6); T(a,"A","Two countries with the same pattern, different sizes")
    for y,(s,d,v,c) in zip((4.3,1.5),(("A","P",100,"#1f5fa8"),("C","Q",10,"#b84a12"))):
        for x,l in ((1.2,s),(8.2,d)): a.add_patch(plt.Circle((x,y),.55,color=c if l in "AC" else "#c9d2d2")); a.text(x,y,l,ha="center",va="center",weight="bold",color="white" if l in "AC" else INK,fontsize=13)
        a.add_patch(FancyArrowPatch((1.8,y),(7.6,y),arrowstyle="-|>",mutation_scale=18,lw=1+v/14,color=c)); a.text(4.7,y+.55+v/220,f"{v} people",ha="center",fontsize=11)
    b=f.add_axes([.53,.18,.2,.62]); x=np.arange(2); b.bar(x-.18,[.18,.006],.34,color=WH,label="REGGE, White 1985"); b.bar(x+.18,[.10,.001],.34,color=OL,label="REGGE-OC, Faust 1988")
    for i,(v1,v2) in enumerate(((.18,.10),(.006,.001))): b.text(i-.18,v1+.005,f"{v1:g}",ha="center",fontsize=9); b.text(i+.18,v2+.005,f"{v2:g}",ha="center",fontsize=9)
    b.set_xticks(x,["1 round","3 rounds"]); b.set_ylabel("Similarity of A and C"); b.set_ylim(0,.27); b.legend(frameon=False,fontsize=8.5,loc="upper right"); T(b,"B","Score")
    c=f.add_axes([.77,.1,.22,.76]); c.axis("off"); T(c,"C","One round, written out")
    c.text(0,.80,"Matched (both formulas)",fontsize=10,weight="bold"); c.text(0,.68,"min(100, 10) from A's side\n+ min(10, 100) from C's side = 20",fontsize=9.5,va="top")
    c.text(0,.40,"REGGE (White 1985) divides by",fontsize=10,weight="bold",color=WH); c.text(0,.32,"all flows of A and C: 100 + 10\n20 / 110 = 0.18",fontsize=9.5,va="top")
    c.text(0,.10,"REGGE-OC (Faust 1988) divides by",fontsize=10,weight="bold",color=OL); c.text(0,.02,"larger flow of each match: 100 + 100\n20 / 200 = 0.10",fontsize=9.5,va="top")
    save(f,"F01_toy")

def F02():  # data
    pt=pd.read_csv(W+"figs/periods.csv"); f,ax=plt.subplots(1,3,figsize=(13,4.2)); f.subplots_adjust(left=.06,right=.98,bottom=.17,top=.85,wspace=.33)
    a=ax[0]; a.plot(pt.period,pt.gross/1e6,color=INK,marker="o",lw=2,mec="white"); a.plot(pt.period,pt.net/1e6,color=MN,marker="o",lw=2,mec="white"); a.text(2020,pt.gross.iloc[-1]/1e6+3,"Gross",ha="right"); a.text(2020,pt.net.iloc[-1]/1e6-7,"Net",ha="right",color=MN)
    a.set_ylim(0,115); a.set_ylabel("Migrants per period (millions)"); a.set_xticks(P,[PL[p] for p in P],rotation=35,fontsize=8.5); a.grid(axis="y",color=GR); T(a,"A","Total flows")
    b=ax[1]; d=nodes.assign(t=np.log10(nodes.out+nodes.inn+1)); b.violinplot([d.t[d.period==p] for p in P],positions=range(6),showmedians=True,widths=.8)
    b.set_xticks(range(6),[PL[p] for p in P],rotation=35,fontsize=8.5); b.set_yticks(range(1,8),["10","100","1k","10k","100k","1M","10M"]); b.set_ylabel("Leaving + arriving per country"); b.grid(axis="y",color=GR); T(b,"B","Countries differ a millionfold")
    c=ax[2]; c.plot(pt.period,100*pt.density,color=INK,marker="o",lw=2,mec="white",label="Pairs with any flow"); c.plot(pt.period,100*pt.top10share,color=MN,marker="s",lw=2,mec="white",label="Share in the 10 largest countries")
    c.set_ylim(0,100); c.set_ylabel("Percent"); c.set_xticks(P,[PL[p] for p in P],rotation=35,fontsize=8.5); c.legend(frameon=False,fontsize=8.5,loc="lower right"); c.grid(axis="y",color=GR); T(c,"C","A dense network")
    save(f,"F02_data")

def F03():  # UCINET check
    f=plt.figure(figsize=(15,6.2)); a=f.add_axes([.15,.24,.17,.6])
    rows=[("Jeff, UCINET 6.841",.931,.939,INK,"o"),("White, gross, 3 rounds",.931,.939,WH,"D"),("White, gross, 2 rounds",.915,.922,MN,"v"),("White, gross, 4 rounds",.938,.948,MN,"^"),("White, net, 3 rounds",.923,.949,MN,"s")]
    for i,(l,g,n,c,m) in enumerate(rows): y=len(rows)-1-i; a.scatter([g],[y+.12],marker=m,s=70,color=c,edgecolor="white",zorder=3); a.scatter([n],[y-.12],marker=m,s=70,facecolor="white",edgecolor=c,lw=1.6,zorder=3)
    a.set_yticks(range(len(rows)),[r[0] for r in rows][::-1],fontsize=9); a.set_xlim(.905,.955); a.axvline(.931,color=GR,lw=1,zorder=0); a.axvline(.939,color=GR,lw=1,zorder=0); a.set_xlabel("Correlation with our earlier matrices"); a.grid(axis="x",color=GR)
    a.legend(handles=[Line2D([],[],marker="o",ls="",color=INK,label="with earlier gross"),Line2D([],[],marker="o",ls="",mfc="white",mec=INK,label="with earlier net")],frameon=False,fontsize=8.5,loc="upper left",bbox_to_anchor=(-.9,-.12),ncol=2); T(a,"A","10-country synthetic test")
    b=f.add_axes([.36,.02,.63,.93]); b.imshow(plt.imread("/mnt/user-data/outputs/white_regge/fig2_layouts.png")); b.axis("off"); f.text(.36,.93,"B",fontsize=11.5,weight="bold"); save(f,"F03_ucinet_check")

def F04():  # iterations and number of roles
    it=pd.read_csv(W+"figs/iterations.csv"); kd=pd.read_csv(V+"k_diagnostics.csv"); ko=pd.read_csv(W+"figs/k_old.csv")
    f,ax=plt.subplots(1,3,figsize=(13,4.3)); f.subplots_adjust(left=.06,right=.98,bottom=.15,top=.85,wspace=.32)
    a=ax[0]; a.plot(it.iteration,it.within,color=INK,marker="o",lw=2,mec="white"); a.plot(it.iteration,it.between,color=MN,marker="s",lw=2,mec="white",ls="--")
    a.text(10,it.within.iloc[-1]+.03,"same period",ha="right"); a.text(10,it.between.iloc[-1]-.06,"different periods",ha="right",color=MN); a.axvline(3,color=WH,lw=1.2,ls=":"); a.text(3.2,.9,"3 rounds used",color=WH,fontsize=9)
    a.set_ylim(0,1.02); a.set_xlabel("Rounds of REGE"); a.set_ylabel("Mean similarity of pairs"); a.grid(axis="y",color=GR); T(a,"A","Periods drift apart after round 3")
    b=ax[1]; b.semilogy(it.iteration,it.max_change,color=INK,marker="o",lw=2,mec="white"); b.set_xlabel("Rounds of REGE"); b.set_ylabel("Largest change in any score"); b.grid(color=GR); T(b,"B","Not converged at 3")
    c=ax[2]
    c.plot(kd.k,kd.r2,color=WH,lw=2,marker="o",mec="white",label="R² (variance explained)"); c.plot(kd.k,kd.silhouette,color=INK,lw=2,ls="--",marker="s",mec="white",label="Silhouette")
    c.axvline(5,color=GR,lw=1.2); c.text(5.15,.535,"k = 5 chosen",fontsize=9,color=MUT,va="top"); c.set_ylim(0,.72); c.set_xlabel("Number of clusters (k)"); c.set_ylabel("Fit"); c.legend(frameon=False,fontsize=8.5,ncol=2,loc="upper center",bbox_to_anchor=(.5,1.0)); c.grid(axis="y",color=GR); T(c,"C","How many roles")
    save(f,"F04_rounds_and_k")

MACRO={"Africa":["Northern Africa","Western Africa","Middle Africa","Eastern Africa","Southern Africa"],"Europe":["Northern Europe","Western Europe","Southern Europe","Eastern Europe"],"Western Asia":["Western Asia"],"South and Central Asia":["Southern Asia","Central Asia"],"East and South-East Asia":["Eastern Asia","South-Eastern Asia"],"Americas":["Northern America","Central America","South America"],"Caribbean":["Caribbean"],"Pacific":["Australia and New Zealand","Melanesia","Micronesia","Polynesia"]}
MC=dict(zip(MACRO,["#8c510a","#2166ac","#d6604d","#e7b800","#1b9e77","#762a83","#5ab4ac","#e7298a"])); R2M={r:m for m,rs in MACRO.items() for r in rs}
def F05():  # tree 2010-15
    S=pd.read_csv(W+"app/white_2015.csv",index_col=0,keep_default_na=False).astype(float); iso=list(S.index); D=1-S.values; np.fill_diagonal(D,0); Z=linkage(squareform(D,checks=False),"average")
    r=ro[ro.period==2015].set_index("iso3"); nm=r.country.to_dict(); reg=r.region.map(R2M).to_dict(); role=r.role.to_dict()
    n=len(iso); sets={i:{role.get(iso[i])} for i in range(n)}
    for j,(x,y,_,_) in enumerate(Z): sets[n+j]=sets[int(x)]|sets[int(y)]
    f=plt.figure(figsize=(10.5,27)); ax=f.add_axes([.03,.025,.6,.93])
    dn=dendrogram(Z,orientation="left",no_labels=True,ax=ax,link_color_func=lambda x:RC.get(next(iter(sets[x])),"#9aa5a5") if len(sets[x])==1 and next(iter(sets[x]))==next(iter(sets[x])) else "#9aa5a5",color_threshold=None)
    lv=dn["leaves"]; ax.spines["left"].set_visible(False); ax.set_xlabel("Distance (1 − similarity)"); ax.set_ylim(0,10*n)
    for k,i in enumerate(lv):
        y=5+10*k; c=iso[i]; ax.add_patch(plt.Rectangle((-0.012,y-4),.008,8,color=MC.get(reg.get(c),"#cccccc"),clip_on=False,transform=ax.transData))
        ax.text(-0.017,y,f"{nm.get(c,c)}",fontsize=6.6,va="center",ha="left",color=INK,clip_on=False)
    ax.set_xlim(max(Z[:,2])*1.02,-0.16); ax.set_xticks([0,.2,.4,.6,.8])
    f.legend(handles=[Patch(color=MC[m],label=m) for m in MC],title="Region (square beside name)",loc="upper left",bbox_to_anchor=(.66,.955),frameon=False,fontsize=9,title_fontsize=9.5)
    f.legend(handles=[Line2D([],[],color=RC[k],lw=4,label=RN[k]) for k in RC]+[Line2D([],[],color="#9aa5a5",lw=4,label="joins roles")],title="Branch color = role",loc="upper left",bbox_to_anchor=(.66,.86),frameon=False,fontsize=9,title_fontsize=9.5)
    f.text(.03,.985,"Similarity tree, 2010–2015 flows, 229 countries",fontsize=14,weight="bold"); f.text(.03,.975,"White's REGGE on gross flows, 3 rounds, average linkage",fontsize=10,color=MUT); save(f,"F05_tree_2010_15")

def F06():
    import shutil
    for e in ("png","pdf"): shutil.copy(V+f"figures/M1_roles.{e}",O+f"F06_roles.{e}")

def F07():  # size and robustness
    f,ax=plt.subplots(1,2,figsize=(13,5.6),gridspec_kw=dict(width_ratios=[1,1.15])); f.subplots_adjust(left=.07,right=.98,bottom=.12,top=.88,wspace=.55)
    a=ax[0]; d=ro.dropna(subset=["role"])
    for k in (2,3,4,1): q=d[d.role==k]; a.scatter(q.outflow.clip(lower=10),q.inflow.clip(lower=10),s=12,color=RC[k],alpha=.75,edgecolor="none",label=RN[k])
    a.plot([10,3e7],[10,3e7],color=MUT,ls="--",lw=1); a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("Leaving per period"); a.set_ylabel("Arriving per period"); a.legend(frameon=False,fontsize=8.5,markerscale=2,loc="upper left"); a.grid(color=GR,lw=.6); T(a,"A","Roles sort countries by volume")
    for i in ["USA","SYR","IND","DEU","ISL","TUV"]:
        q=d[(d.iso3==i)&(d.period==2015)]
        if len(q): a.annotate(i,(q.outflow.iloc[0],q.inflow.iloc[0]),xytext=(4,4),textcoords="offset points",fontsize=8.5)
    b=ax[1]; r=pd.read_csv(V+"robustness.csv"); r=r[r.measure=="ARI"].iloc[::-1]
    lab={"Same number of classes from total flow alone":"Volume bands alone (no REGE)","Each period clustered alone (mean over periods)":"Each period on its own","Minimisation estimate, same number of clusters":"Other flow estimate (minimisation), k = 5","Minimisation estimate, its own number of clusters":"Other flow estimate, its own k"}
    cols=[WH if v>=.7 else ("#d8a07a" if v>=.4 else "#c9d2d2") for v in r.value]; b.barh(range(len(r)),r.value,color=cols); b.set_yticks(range(len(r)),[lab.get(c,c[0].upper()+c[1:]) for c in r.check],fontsize=9)
    for i,v in enumerate(r.value): b.text(v+.01,i,f"{v:.2f}",va="center",fontsize=9)
    b.set_xlim(0,1.05); b.set_xlabel("Agreement with the main roles (adjusted Rand index)"); b.grid(axis="x",color=GR); T(b,"B","What changes the roles")
    save(f,"F07_size_and_robustness")

def F08():  # geography
    nb=pd.read_csv(V+"geography_neighbours.csv"); m=pd.concat([pd.read_csv(W+"mech_1.csv"),pd.read_csv(W+"mech_2.csv")])
    f,ax=plt.subplots(1,3,figsize=(14,4.6)); f.subplots_adjust(left=.06,right=.98,bottom=.2,top=.85,wspace=.35)
    a=ax[0]
    for k,c,l,y in (("most similar in REGE",WH,"Most similar country",None),("closest in size",OL,"Closest in size",None),("any other country",MN,"Any two countries",None)):
        v=nb[nb.comparison==k].set_index("period").median_km[P]/1000; a.plot(range(6),v,color=c,lw=2,marker="o",mec="white",label=l)
    a.set_ylim(0,9.5); a.set_xticks(range(6),[PL[p] for p in P],rotation=35,fontsize=8.5); a.set_ylabel("Median distance (thousand km)"); a.legend(frameon=False,fontsize=8.5,loc="center right"); a.grid(axis="y",color=GR); T(a,"A","Similar countries are near")
    b=ax[1]; nul=m[m.version.str.startswith("null")]; ob=m[m.version=="White"].set_index("period")
    for i,p in enumerate(P):
        q=nul[nul.period==p].nn_km/1000; b.scatter(np.full(len(q),i)+np.random.default_rng(i).uniform(-.18,.18,len(q)),q,s=7,color="#b8c2c2",zorder=1); b.scatter([i],[ob.nn_km[p]/1000],s=70,color=WH,edgecolor="white",zorder=3)
    b.set_xticks(range(6),[PL[p] for p in P],rotation=35,fontsize=8.5); b.set_ylabel("Median km to most similar country (thousands)"); b.set_ylim(0,9.5); b.grid(axis="y",color=GR)
    b.legend(handles=[Line2D([],[],marker="o",ls="",color=WH,label="Observed"),Line2D([],[],marker="o",ls="",color="#b8c2c2",label="99 networks, partners shuffled")],frameon=False,fontsize=8.5,loc="upper left"); T(b,"B","Not chance")
    c=ax[2]; vs=[("White","White",WH,"o"),("White, no self-match","White, shared partner\nnot matched to itself",MN,"^")]
    for v,l,col,mk in vs: q=m[m.version==v].set_index("period").loc[P]; c.plot(range(6),q.nn_km/1000,color=col,lw=2,marker=mk,mec="white",label=l)
    c.set_xticks(range(6),[PL[p] for p in P],rotation=35,fontsize=8.5); c.set_ylabel("Median km to most similar country (thousands)"); c.set_ylim(0,9.5); c.legend(frameon=False,fontsize=8.5,loc="upper left"); c.grid(axis="y",color=GR); T(c,"C","Why: shared partners")
    save(f,"F08_geography")

def F09():  # QAP
    vv=[("","White",WH,"o"),("_min","Other flow estimate",MN,"^")]; Q={t:pd.read_csv(V+f"geography_qap{t}.csv") for t,*_ in vv if os.path.exists(V+f"geography_qap{t}.csv")}
    terms=[("log_distance","Distance (log km)"),("shared_border","Shared border"),("same_region","Same subregion"),("population_difference","Population difference"),("conflict_difference","Conflict deaths difference"),("income_difference","Income difference")]
    f=plt.figure(figsize=(14,6.4)); a=f.add_axes([.06,.14,.2,.68])
    for j,(t,l,c,mk) in enumerate(vv):
        if t not in Q: continue
        q=Q[t].drop_duplicates("period").set_index("period").loc[P]; a.plot(range(6),q.r2_size,color=c,lw=2,marker=mk,mec="white",label=l); a.plot(range(6),q.r2_full,color=c,lw=1.2,ls=":",marker=mk,ms=4)
    a.set_xticks(range(6),[PL[p] for p in P],rotation=35,fontsize=8.5); a.set_ylim(0,1); a.set_ylabel("Variance of similarity explained (R²)"); a.grid(axis="y",color=GR); a.legend(frameon=False,fontsize=8.5,loc="lower right"); a.text(0,.93,"solid: size terms only\ndotted: all terms",fontsize=8.5,color=MUT,va="top"); T(a,"A","Size explains most")
    for k,(term,lab) in enumerate(terms):
        b=f.add_axes([.34+(k%3)*.225,.52-(k//3)*.42,.19,.3]); b.axhline(0,color=MUT,lw=.9)
        for j,(t,l,c,mk) in enumerate(vv):
            if t not in Q: continue
            q=Q[t][Q[t].term==term].set_index("period").loc[P]; x=np.arange(6)+(j-.5)*.24; sg=q.p_qap<.05
            b.scatter(x[sg.values],q.beta[sg],marker=mk,s=34,color=c,edgecolor="white",zorder=3); b.scatter(x[~sg.values],q.beta[~sg],marker=mk,s=30,facecolor="white",edgecolor=c,zorder=3)
        b.set_title(lab,fontsize=10,loc="left",weight="bold"); b.set_xticks(range(6),[str(p)[2:] if k>=3 else "" for p in P],fontsize=8); b.grid(axis="y",color=GR); b.tick_params(labelsize=8)
        if k%3==0: b.set_ylabel("β (SD per SD)",fontsize=8.5)
    f.text(.34,.88,"B   Effects beyond size, by period (filled: QAP p < 0.05; x axis: period end year)",fontsize=11.5,weight="bold"); save(f,"F09_qap")

def F10():  # drivers
    rd=pd.read_csv(V+"role_drivers.csv"); ck=pd.read_csv(V+"change_drivers_checks.csv")
    TL={"gdp_pc":"Income","conflict_deaths":"Conflict deaths","drought12_ext":"Drought extent","spei48_dec":"Wetter start (SPEI-48)","flood_affected":"Flood affected","storm_affected":"Storm affected","log_pop":"Population"}
    f=plt.figure(figsize=(14,6)); 
    for k,(role,ttl) in enumerate((("hub","A   Hub (V1)"),("small","B   Small or very small (V3, V4)"))):
        a=f.add_axes([.14+k*.24,.12,.17,.72]); terms=list(TL)
        for j,(mod,c,mk) in enumerate((("drivers",MN,"o"),("drivers + population",WH,"D"))):
            q=rd[(rd.role==role)&(rd.model==mod)].set_index("term")
            for i,t in enumerate(terms):
                if t not in q.index: continue
                y=len(terms)-1-i+(.15 if j==0 else -.15); w=q.loc[t]; a.plot([max(w.or_low,1e-3),min(w.or_high,1e3)],[y,y],color=c,lw=1.6); a.scatter(w.odds_ratio,y,marker=mk,s=34,color=c,edgecolor="white",zorder=3)
        a.set_xscale("log"); a.set_xlim(.02,60); a.axvline(1,color=MUT,lw=.9); a.set_yticks(range(len(terms)),[TL[t] for t in terms][::-1] if k==0 else [""]*len(terms)); a.set_xlabel("Odds ratio per SD (log)"); a.grid(axis="x",color=GR); a.set_title(ttl,fontsize=11.5,weight="bold",loc="left")
        if k==0: a.legend(handles=[Line2D([],[],marker="o",color=MN,label="Drivers"),Line2D([],[],marker="D",color=WH,label="Drivers + population")],frameon=False,fontsize=8.5,loc="lower left")
    chk=["main","minimisation estimate","without small and micro countries","country trends","placebo: next period's drivers"]; CL={"main":"Main","minimisation estimate":"Other flow estimate","without small and micro countries":"Without V3, V4","country trends":"Country trends","placebo: next period's drivers":"Placebo (next period)"}
    for k,(term,out,ttl) in enumerate((("conflict_deaths","log_out","C   Conflict deaths → leaving"),("gdp_pc","log_in","D   Income → arriving"),("drought12_ext","log_total","E   Drought extent → all movement"))):
        a=f.add_axes([.71,.7-k*.29,.27,.2]); q=ck[(ck.term==term)&(ck.outcome==out)].set_index("check")
        for i,c in enumerate(chk):
            if c not in q.index: continue
            w=q.loc[c]; y=len(chk)-1-i; col=WH if c=="main" else (MN if "placebo" not in c else "#b8c2c2"); a.plot([w.pct_low,w.pct_high],[y,y],color=col,lw=1.8); a.scatter(w.percent,y,s=30,color=col,edgecolor="white",zorder=3)
        a.axvline(0,color=MUT,lw=.9); a.set_yticks(range(len(chk)),[CL[c] for c in chk][::-1],fontsize=8); a.tick_params(axis="x",labelsize=8); a.grid(axis="x",color=GR); a.set_title(ttl,fontsize=10.5,weight="bold",loc="left")
        if k==2: a.set_xlabel("Change per SD (%), 95% interval",fontsize=9)
    save(f,"F10_drivers")

def F11():  # refugees
    rows=[]; cur=None
    for l in open(W+"refv.log"):
        m=re.match(r"ties>=(\d+) (\w+)",l)
        if m: cur=(int(m.group(1)),m.group(2)); continue
        m=re.match(r"\s+k(\d) sil ([\d.-]+) ARI direction classes ([\d.-]+) persist ([\d.]+)",l)
        if m and cur: rows.append(dict(ties=cur[0],tf=cur[1],k=int(m.group(1)),sil=float(m.group(2)),ari=float(m.group(3)),persist=float(m.group(4))))
    d=pd.DataFrame(rows); f,ax=plt.subplots(1,2,figsize=(11.5,4.4)); f.subplots_adjust(left=.08,right=.97,bottom=.15,top=.84,wspace=.3)
    ST={(1,"raw"):(OL,"--","Ties ≥ 1, raw flows"),(1,"log"):(OL,"-","Ties ≥ 1, log flows"),(100,"raw"):(WH,"--","Ties ≥ 100, raw flows"),(100,"log"):(WH,"-","Ties ≥ 100, log flows")}
    for (t,tf),(c,ls,l) in ST.items():
        q=d[(d.ties==t)&(d.tf==tf)]; ax[0].plot(q.k,q.ari,color=c,ls=ls,lw=2,marker="o",mec="white",label=l); ax[1].plot(q.k,q.sil,color=c,ls=ls,lw=2,marker="o",mec="white")
    ax[0].set_ylim(-.05,1); ax[0].set_xlabel("Number of clusters (k)"); ax[0].set_ylabel("Agreement with direction classes (ARI)"); ax[0].legend(frameon=False,fontsize=8.5,loc="center right"); ax[0].grid(axis="y",color=GR); T(ax[0],"A","Recovering the refugee classes")
    ax[0].set_xticks(range(2,7)); ax[1].set_xticks(range(2,7)); ax[1].set_ylim(0,.7); ax[1].set_xlabel("Number of clusters (k)"); ax[1].set_ylabel("Average silhouette"); ax[1].grid(axis="y",color=GR); T(ax[1],"B","Separation"); save(f,"F11_refugees")

for fn in (F01,F02,F03,F04,F05,F06,F07,F08,F09,F10,F11): fig(fn)
print("done",done)
