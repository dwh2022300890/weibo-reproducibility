"""Paired Monte Carlo contrasts of asynchronous versus synchronous SIR activation."""
import argparse
import csv
import math
import statistics
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

BANDS = ((0,25),(35,65),(75,100))
CONTRASTS = ("middle_minus_low","high_minus_middle")
Z = statistics.NormalDist().inv_cdf(.975)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))


def percent(value):
    return int(Fraction(value)*100)


def run(source,out):
    baseline=read(source/"baseline_trials.csv")
    assert len(baseline)==2100
    base_cells=defaultdict(set)
    for r in baseline:
        assert r["pool"]=="shared" and r["tau"]=="10" and r["beta_o"]==r["beta_r"]
        assert r["m_planned"]==r["m_started"]
        base_cells[percent(r["beta_o"])].add(int(r["replicate"]))
    assert set(base_cells)==set(range(0,101,5))
    assert all(s==set(range(100)) for s in base_cells.values())

    cells={}
    all_runs=read(source/"mechanism_trials.csv")
    assert len(all_runs)==31500
    for r in all_runs:
        if r["mode"]!="factorial":
            continue
        assert r["seed_policy"]=="replace" and r["tie_rule"]=="contact_lottery"
        assert r["m_started"]==r["m_planned"]=="3"
        key=(r["pool"],Fraction(r["beta_r"]),int(r["replicate"]),percent(r["beta_o"]),int(r["tau"]))
        assert key not in cells
        cells[key]=r
    assert len(cells)==25200
    prev={(r["pool"],Fraction(r["beta_r"]),int(r["tau"]),r["contrast"]):float(r["delta"])
          for r in read(source/"paired_band_contrasts.csv")
          if r["mode"]=="factorial" and r["metric"]=="nr_per_started"}
    groups=defaultdict(list)
    for pool,br,rep,bo,tau in cells:
        if tau!=0:
            continue
        a,b=cells[pool,br,rep,bo,0],cells[pool,br,rep,bo,10]
        assert (a["rng_seed"],a["original_seed"])==(b["rng_seed"],b["original_seed"])
        groups[pool,br,rep].append((bo,Fraction(a["nr_total"])/3,Fraction(b["nr_total"])/3))
    outrows=[]
    for pool in ("shared","independent"):
        for br in (Fraction("0.15"),Fraction("0.30"),Fraction("0.50")):
            by_tau={0:[[],[]],10:[[],[]]}
            for rep in range(100):
                g=groups[pool,br,rep]
                assert len(g)==21
                for tau,col in ((0,1),(10,2)):
                    means=[]
                    for lo,hi in BANDS:
                        arr=[r[col] for r in g if lo<=r[0]<=hi]
                        means.append(sum(arr)/len(arr))
                    for j in range(2):
                        by_tau[tau][j].append(means[j+1]-means[j])
            for j,label in enumerate(CONTRASTS):
                sync,async_=by_tau[0][j],by_tau[10][j]
                avg=lambda x:float(sum(x)/len(x))
                assert math.isclose(avg(sync),prev[pool,br,0,label],abs_tol=1e-12)
                assert math.isclose(avg(async_),prev[pool,br,10,label],abs_tol=1e-12)
                paired=[float(b-a) for a,b in zip(sync,async_)]
                if pool=="independent":
                    assert not any(paired)
                delta=statistics.mean(paired)
                se=statistics.stdev(paired)/math.sqrt(len(paired))
                outrows.append(dict(pool=pool,beta_r=float(br),metric="nr_per_started",contrast=label,
                                    paired_replicates=len(paired),sync_band_difference=avg(sync),
                                    async_band_difference=avg(async_),async_minus_sync=delta,
                                    paired_mc_se=se,ci95_low=delta-Z*se,ci95_high=delta+Z*se))
    with (out/"paired_async_minus_sync.csv").open("x",encoding="utf-8-sig",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(outrows[0]))
        writer.writeheader()
        writer.writerows(outrows)
    print("Verified 2,100 common-rate baseline trials and 12 direct paired estimates.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    run(a.source,a.out)

