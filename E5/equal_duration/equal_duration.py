"""Compare the fixed 40-step and equal repost-follow-up SIR designs."""
import argparse,csv,math,statistics,sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parent))
import simulate as s
import numpy as np

BANDS=((0,25),(35,65),(75,100))
CONTRASTS=("middle_minus_low","high_minus_middle")
BR=(.15,.30,.50)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def bo_index(x):
    return round(100*float(x))


def run(original,closeout,out):
    old={(int(r["replicate"]),float(r["beta_r"]),bo_index(r["beta_o"]),int(r["tau"])):r
         for r in read(original/"mechanism_trials.csv") if r["mode"]=="factorial" and r["pool"]=="shared"}
    assert len(old)==100*3*21*2
    rows=[]
    for rep in range(s.REPS):
        seed=int(np.random.SeedSequence([s.MASTER,rep]).generate_state(1,dtype=np.uint64)[0])
        rng=np.random.default_rng(seed)
        o=int(rng.integers(s.N))
        v=np.arange(s.N)
        candidates=v[(abs(v//s.SIZE-o//s.SIZE)+abs(v%s.SIZE-o%s.SIZE))>=s.DISTANCE]
        priority=rng.permutation(candidates)
        rng.integers(1,6)  # Preserve the original draw of the unused baseline M.
        def noise(t):
            return (rng.random((2,t,s.N,4),dtype=np.float32),rng.random((2,t,s.N),dtype=np.float32),
                    rng.random((2,t,s.N,4),dtype=np.float32))
        original_noise=noise(40)
        extra_noise=noise(10)
        extended_noise=tuple(np.concatenate((a,b),axis=1) for a,b in zip(original_noise,extra_noise))
        for br in BR:
            for bo in s.GRID:
                for tau in (0,10):
                    key=rep,br,bo_index(bo),tau
                    ref=old[key]
                    at40=s.case(o,priority,3,tau,True,"replace",bo,br,original_noise,horizon=40)
                    assert int(ref["rng_seed"])==seed and int(ref["original_seed"])==o
                    for k,z in at40.items():
                        if k in ref:
                            assert str(z)==ref[k],(key,k,z,ref[k])
                    extended=at40 if tau==0 else s.case(o,priority,3,tau,True,"replace",bo,br,extended_noise,horizon=50)
                    assert extended["no"]>=at40["no"] and extended["nr_total"]>=at40["nr_total"]
                    assert all(extended[k]==at40[k] for k in ("m_started","replacements","original_before_activation","preferred_already_original"))
                    for design,h,z in (("fixed_total_40",40,at40),("equal_repost_40",tau+40,extended)):
                        assert z["m_started"]==3 and z["active_original"]<=z["no"] and z["active_repost"]<=z["nr_total"]
                        assert z["active_original"]+z["active_repost"]==z["active_at_horizon"]
                        rows.append(dict(design=design,replicate=rep,rng_seed=seed,original_seed=o,
                                         beta_o=float(bo),beta_r=br,tau=tau,read_step=h,repost_updates=h-tau,**z))
        if rep%20==19:
            print("Verified original 40-step trajectories and extended",rep+1,flush=True)
    s.csv_write(out/"trials_by_readout.csv",rows)
    cells=defaultdict(list)
    byrep=defaultdict(dict)
    for r in rows:
        key=(r["design"],r["beta_r"],r["tau"])
        cells[*key,r["beta_o"]].append(r)
        byrep[*key,r["replicate"]][bo_index(r["beta_o"])]=r["nr_per_started"]
    summary=[]
    for (design,br,tau,bo),rs in sorted(cells.items()):
        assert len(rs)==100
        row=dict(design=design,beta_r=br,tau=tau,beta_o=bo,read_step=rs[0]["read_step"],
                 repost_updates=rs[0]["repost_updates"],repeats=len(rs))
        for metric in ("no","nr_per_started","active_original","active_repost"):
            avg,lo,hi=interval([r[metric] for r in rs])
            row.update({metric+"_mean":avg,metric+"_95_low":lo,metric+"_95_high":hi})
        for metric in ("active_original","active_repost"):
            row[metric+"_nonzero_runs"]=sum(r[metric]>0 for r in rs)
        summary.append(row)
    s.csv_write(out/"scan_point_summary.csv",summary)

    old_effect={(float(r["beta_r"]),r["contrast"]):r for r in read(closeout/"paired_async_minus_sync.csv")
                if r["pool"]=="shared"}
    contrasts=[]
    for br in BR:
        for j,name in enumerate(CONTRASTS):
            row=dict(beta_r=br,contrast=name,paired_repeats=100)
            paired={}
            for design in ("fixed_total_40","equal_repost_40"):
                def diff(tau,rep):
                    points=byrep[design,br,tau,rep]
                    means=[statistics.mean(v for k,v in points.items() if lo<=k<=hi) for lo,hi in BANDS]
                    return means[j+1]-means[j]
                sync=[diff(0,r) for r in range(100)]
                async_=[diff(10,r) for r in range(100)]
                ds=[b-a for a,b in zip(sync,async_)]
                paired[design]=ds
                avg,lo,hi=interval(ds)
                row.update({design+"_sync_difference":statistics.mean(sync),
                            design+"_async_difference":statistics.mean(async_),
                            design+"_async_minus_sync":avg,design+"_95_low":lo,design+"_95_high":hi})
                if design=="fixed_total_40":
                    ref=old_effect[br,name]
                    assert all(math.isclose(x,float(ref[k]),abs_tol=1e-12)
                               for x,k in zip((avg,lo,hi),("async_minus_sync","ci95_low","ci95_high")))
            avg,lo,hi=interval([b-a for a,b in zip(paired["fixed_total_40"],paired["equal_repost_40"])])
            row.update(equal_minus_fixed=avg,equal_minus_fixed_95_low=lo,equal_minus_fixed_95_high=hi)
            contrasts.append(row)
    s.csv_write(out/"paired_difference_comparison.csv",contrasts)
    plot(summary,out)
    print("Verified 12,600 saved trajectories, six old contrasts and all new paired cells.",flush=True)


def interval(values):
    avg=statistics.mean(values)
    half=s.NORMAL*statistics.stdev(values)/math.sqrt(len(values))
    return avg,avg-half,avg+half


def plot(rows,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(12.6,4.8),sharey=True,layout="constrained")
    lines=(("fixed_total_40",0,"#215c83","-","Sync · read at 40"),
           ("fixed_total_40",10,"#a95134","--","Async · read at 40"),
           ("equal_repost_40",10,"#327754","-","Async · read at 50"))
    for ax,br in zip(axes,BR):
        for design,tau,color,style,label in lines:
            block=sorted((r for r in rows if (r["design"],r["tau"],r["beta_r"])==(design,tau,br)),
                         key=lambda r:r["beta_o"])
            x,y,lo,hi=([r[k] for r in block] for k in ("beta_o","nr_per_started_mean",
                                                       "nr_per_started_95_low","nr_per_started_95_high"))
            ax.plot(x,y,c=color,ls=style,lw=1.7,label=label)
            ax.fill_between(x,lo,hi,color=color,alpha=.12,linewidth=0)
        ax.set(title=rf"$\beta_R={br:.2f}$",xlabel=r"Original transmission $\beta_O$",xlim=(0,1))
        ax.grid(alpha=.18)
    axes[0].set_ylabel(r"Mean cumulative size $N_R$ per started repost source")
    axes[0].legend(fontsize=8,loc="upper right")
    fig.suptitle("Shared pool | Fixed cutoff versus equal repost follow-up")
    fig.supxlabel("Shading: pointwise 95% Monte Carlo mean intervals. Synchronous readout is shared by both designs.",fontsize=9)
    fig.savefig(out/"equal_duration_comparison.png",dpi=220)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("original","closeout","out"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    run(a.original,a.closeout,a.out)

