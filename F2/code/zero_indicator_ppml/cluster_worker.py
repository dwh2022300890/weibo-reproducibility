"""Compute one original-post shard's PPML scores and standardization terms."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fit_ppml as f
import numpy as np
heat=sys.argv[1];k=int(sys.argv[2]);cap=20 if heat=="h" else 19
name="reposts_vs_"+heat
sp=f.model(cap)
z=np.load(f.ROOT/(name+"_solution.npz"));beta=z["beta"];p=len(beta);nh=sp[0].size
file=f.DATA/f"{k:03}.parquet"
ids=np.unique(f.pq.read_table(file,columns=["oid"])["oid"].to_numpy())
scores=np.zeros((len(ids),p));used=np.zeros(len(ids),bool)
ts=0.;tg=np.zeros(p);obs=np.zeros((cap+2,2),dtype=np.int64)
for _,a,X in f.chunks(heat,cap,sp,[file]):
 eta=X@beta;residual=a["y"]-np.exp(eta)
 oi=a["oid"];starts=np.r_[0,np.flatnonzero(oi[1:]!=oi[:-1])+1]
 sc=np.add.reduceat(X*residual[:,None],starts,axis=0)
 at=np.searchsorted(ids,oi[starts]);scores[at]+=sc;used[at]=True
 X[:,1:1+nh]=0;X[:,-1]=0
 factor=np.exp(X@beta);ts+=factor.sum();tg+=X.T@factor
 bins=np.where(a[heat]>0,np.floor(np.log2(np.maximum(a[heat],1))),-1).astype(int)+1
 obs[:,0]+=np.bincount(bins,minlength=cap+2)
 for b in np.unique(bins):obs[b,1]+=int(a["y"][bins==b].sum())
out=f.ROOT/"cluster_parts"/heat
out.mkdir(parents=True,exist_ok=True)
np.savez(out/f"{k:03}.npz",meat=scores.T@scores,clusters=used.sum(),time_sum=ts,time_grad=tg,observed=obs)

