"""Summarize the runs and render baseline, factorial and rule-sensitivity figures."""
import csv,math,os,sys
from collections import defaultdict
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parent))
from simulate import REPS,NORMAL,GRID,csv_write

root=Path(sys.argv[1])
KEY=("mode","pool","tau","seed_policy","tie_rule","beta_r")
METRICS=("no","nr_per_started","nr_per_planned","nr_total","m_started")

def read(stage):
    with (root/(stage+"_trials.csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def summary(x):
    x=np.asarray(x,dtype=float)
    if not len(x):
        return [None]*5
    mean=x.mean()
    half=NORMAL*x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else np.nan
    return [mean,mean-half,mean+half,*np.quantile(x,[.025,.975])]

def prefix(row):
    return tuple(row[k] for k in KEY)

def emit(key,metric,s):
    return {metric+"_"+field:v for field,v in zip(("mean","mean95_low","mean95_high","trial_p025","trial_p975"),s)}

def grouped(rows,fn):
    out=defaultdict(list)
    for r in rows:
        out[fn(r)].append(r)
    return out

def val(rows,key):
    return [float(r[key]) for r in rows if r[key]!=""]

def summarize(rows):
    out=[]
    for key,g in grouped(rows,lambda r:(*prefix(r),r["beta_o"])).items():
        assert len(g)==REPS and len({r["replicate"] for r in g})==REPS
        row=dict(zip((*KEY,"beta_o"),key))
        row.update(repeats=len(g),n_with_started_nr=len(val(g,"nr_per_started")),
                   m_planned_mean=np.mean(val(g,"m_planned")),
                   repeats_with_fewer_seeds=sum(int(r["m_started"])<int(r["m_planned"]) for r in g),
                   repeats_with_replacement=sum(int(r["replacements"])>0 for r in g),
                   preferred_already_original_mean=np.mean(val(g,"preferred_already_original")),
                   original_before_activation_mean=np.mean(val(g,"original_before_activation")))
        for m in METRICS:
            row.update(emit(key,m,summary(val(g,m))))
        out.append(row)
    return out

def baseline_binned(rows):
    result=[]
    rng=np.random.default_rng(20261111)
    draws=rng.integers(0,REPS,size=(2000,REPS))
    for lo,g in sorted(grouped(rows,lambda r:int(r["no"])//20*20).items()):
        ids=np.array([int(r["replicate"]) for r in g])
        values=np.array(val(g,"nr_per_started"))
        sums=np.bincount(ids,weights=values,minlength=REPS)
        counts=np.bincount(ids,minlength=REPS)
        n=counts[draws].sum(1)
        estimates=sums[draws].sum(1)[n>0]/n[n>0]
        l,h=np.quantile(estimates,[.025,.975])
        result.append(dict(no_lo=lo,no_hi_exclusive=lo+20,trials=len(g),
                           independent_replicates=len(set(ids)),nr_mean=values.mean(),
                           nr_mean95_low=l,nr_mean95_high=h,
                           nr_trial_p025=np.quantile(values,.025),nr_trial_p975=np.quantile(values,.975)))
    return result

def contrasts(rows):
    out=[]
    windows=((0,.25),(.35,.65),(.75,1))
    for key,g in grouped(rows,prefix).items():
        reps=grouped(g,lambda r:r["replicate"])
        for metric in ("nr_per_started","nr_per_planned"):
            means=[]
            for v in reps.values():
                per=[val([r for r in v if lo<=float(r["beta_o"])<=hi],metric) for lo,hi in windows]
                means.append([np.mean(x) if x else np.nan for x in per])
            for j,label in enumerate(("middle_minus_low","high_minus_middle")):
                ar=np.asarray(means)
                diff=ar[:,j+1]-ar[:,j]
                diff=diff[np.isfinite(diff)]
                stats=summary(diff)
                out.append(dict(zip(KEY,key),metric=metric,contrast=label,paired_replicates=len(diff),
                                delta=stats[0],ci95_low=stats[1],ci95_high=stats[2]))
    return out

def vals(g,k):
    return np.array([float(r[k]) if r[k] is not None else np.nan for r in g])

def line(ax,x,g,key,**kw):
    y=vals(g,key+"_mean")
    ax.plot(x,y,**kw)
    ax.fill_between(x,vals(g,key+"_mean95_low"),vals(g,key+"_mean95_high"),
                    color=kw.get("color"),alpha=.13,linewidth=0)

def draw(binned,means):
    fig,ax=plt.subplots(figsize=(8.2,4.6),layout="constrained")
    g=[r for r in binned if r["independent_replicates"]>=10]
    x=vals(g,"no_lo")+10
    ax.bar(x,vals(g,"nr_mean"),width=18,color="#397a96",alpha=.82)
    a=vals(g,"nr_mean")
    ax.errorbar(x,a,yerr=[np.maximum(0,a-vals(g,"nr_mean95_low")),np.maximum(0,vals(g,"nr_mean95_high")-a)],
                fmt="none",ecolor="#243a45",lw=.85)
    ax.set(xlim=(0,900),xlabel="Original-post cumulative size $N_O$",
           ylabel="Mean size per started repost source $N_R$",title="Lattice baseline | Shared pool, delayed reposts, common transmission")
    ax.grid(axis="y",alpha=.2)
    fig.supxlabel("20-node bins; shown with ≥10 replicate IDs. Error bars bootstrap replicate IDs.",fontsize=9)
    fig.savefig(root/"baseline_no_nr.png",dpi=210)
    plt.close(fig)
    design=[("shared","0","#2278a0"),("shared","10","#a1502d"),("independent","0","#478455"),
            ("independent","10","#805b9f")]
    fig,axes=plt.subplots(2,3,figsize=(13,7.5),sharey="row",layout="constrained")
    for j,br in enumerate(("0.15","0.3","0.5")):
        for pool,tau,color in design:
            g=sorted([r for r in means if r["mode"]=="factorial" and r["beta_r"]==br and r["pool"]==pool and r["tau"]==tau],
                     key=lambda r:float(r["beta_o"]))
            label=f"{pool}, delay {tau}"
            for i,key in enumerate(("beta_o","no_mean")):
                line(axes[i,j],vals(g,key),g,"nr_per_started",color=color,marker=".",ms=3,
                     ls="-" if pool=="shared" else "--",label=label)
                axes[i,j].grid(alpha=.18)
        axes[0,j].set(title=f"Fixed $\\beta_R$ = {br}",xlabel="$\\beta_O$")
        axes[1,j].set(xlabel="Mean $N_O$ at each $\\beta_O$")
    axes[0,0].legend(fontsize=8)
    for ax in axes[:,0]:
        ax.set_ylabel("Mean $N_R$ per started source")
    fig.suptitle("Four mechanism conditions | 100 matched replicates per setting")
    fig.supxlabel("Shading: pointwise 95% Monte Carlo mean intervals. Bottom row links parameter-cell means.",fontsize=9)
    fig.savefig(root/"factorial_curves.png",dpi=210)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.4,4.7),layout="constrained")
    for policy,tie,metric,color,style,label in (
        ("replace","contact_lottery","nr_per_started","#2278a0","-","Replace unavailable candidates"),
        ("reserve","contact_lottery","nr_per_started","#478455","-","Reserve candidates"),
        ("skip","contact_lottery","nr_per_started","#a1502d","-","Skip, per started source"),
        ("skip","contact_lottery","nr_per_planned","#a1502d",":","Skip, per planned source"),
        ("replace","original_first","nr_per_started","#805b9f","--","Replace, original wins ties"),
    ):
        g=sorted([r for r in means if r["pool"]=="shared" and r["tau"]=="10" and
                  r["beta_r"]=="0.3" and r["seed_policy"]==policy and r["tie_rule"]==tie and r["mode"]!="manuscript_baseline"],
                 key=lambda r:float(r["beta_o"]))
        line(ax,vals(g,"beta_o"),g,metric,color=color,ls=style,label=label)
    ax.set(xlabel="$\\beta_O$",ylabel="Mean repost cumulative size per source",
           title="Unspecified rule sensitivity | Shared pool, delay 10, $\\beta_R=0.30$")
    ax.grid(alpha=.2)
    ax.legend(fontsize=8)
    fig.savefig(root/"rule_sensitivity.png",dpi=210)
    plt.close(fig)

base=read("baseline")
mech=read("mechanism")
assert len(base)==21*REPS and len(mech)==(12+3)*21*REPS
for r in base+mech:
    n,m,rt,orig=(int(r[k]) for k in ("m_planned","m_started","nr_total","no"))
    assert 0<=m<=n and rt>=m and orig>=1
    assert r["pool"]!="shared" or orig+rt<=900
    assert r["seed_policy"]=="skip" or n==m
    assert math.isclose(float(r["nr_per_planned"]),rt/n)
    assert (m and math.isclose(float(r["nr_per_started"]),rt/m)) or (not m and not r["nr_per_started"])
for g in grouped([r for r in mech if r["pool"]=="independent"],lambda r:(r["beta_r"],r["tau"],r["replicate"])).values():
    assert len(g)==21 and len({r["nr_total"] for r in g})==1
bins=baseline_binned(base)
means=summarize(mech)
csv_write(root/"baseline_binned.csv",bins)
csv_write(root/"baseline_beta_summary.csv",summarize(base))
csv_write(root/"mechanism_summary.csv",means)
csv_write(root/"paired_band_contrasts.csv",contrasts(mech))
draw(bins,means)
print("Verified all trial counts, actual M, ownership and exact independence across beta_o.")

