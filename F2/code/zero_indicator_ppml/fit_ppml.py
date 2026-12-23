"""F.2 PPML refit on the original full April count-outcome sample."""
import os,sys,json,csv,time,gc
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
ROOT=Path(__file__).resolve().parent
OLD=Path(os.environ.get("WEIBO_F2_LEGACY",str(Path(__file__).resolve().parents[2]/"legacy_input")))
DATA=Path(os.environ.get("WEIBO_F2_DATA","C:/Users/Administrator/Documents/Codex/2026-11-10/zhe/work/supplement_2026-11-11/counts"))
sys.path[:0]=[str(ROOT),"D:/weibo_april_filtered/figure2_inference_2026-11-09/runtime_deps"]
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from model_basis import model,design as base_design
def design(sp,h,delay,age):
 return np.column_stack((base_design(sp,h,delay,age),(h==0).astype(float)))
Z=1.959963984540054
SIM=2.241402727604945

def save(name,rows):
 with (ROOT/name).open("w",encoding="utf-8-sig",newline="") as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def read(p):
 with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))

def chunks(heat,cap,sp,files=None):
 for file in files or sorted(DATA.glob("???.parquet")):
  gc.collect();pa.default_memory_pool().release_unused()
  for b in pq.ParquetFile(file).iter_batches(batch_size=8192,columns=["oid","y",heat,"delay","age"]):
   a={n:b.column(j).to_numpy(zero_copy_only=False) for j,n in enumerate(b.schema.names)}
   keep=(a[heat]>=0)&(a[heat]<2**(cap+1))
   a={n:v[keep] for n,v in a.items()}
   if len(a["y"]):
    yield file,a,design(sp,a[heat],a["delay"],a["age"])

def inverse(H):
 scale=np.sqrt(np.diag(H))
 norm=H/np.outer(scale,scale)
 cond=np.linalg.cond(norm)
 assert cond<1e11,cond
 return np.linalg.inv(norm)/np.outer(scale,scale),cond

def stats(beta,heat,cap,sp):
 p=len(beta);H=np.zeros((p,p));score=np.zeros(p);ll=0.;n=0
 for _,a,X in chunks(heat,cap,sp):
  eta=X@beta
  if eta.max()>700:return None
  mu=np.exp(eta)
  H+=(X.T*mu)@X
  score+=X.T@(a["y"]-mu)
  ll+=np.sum(a["y"]*eta-mu);n+=len(mu)
 return H,score,float(ll),n

def fit(heat,cap,expected):
 name="reposts_vs_"+heat
 old=read(OLD/"03_repost_counts"/(name+"_support.csv"))
 support={int(r["heat_bin"]):r for r in old}
 sp=model(cap)
 for spline,n,u in zip(sp,(65536,86401,172801),(1,3600,3600)):spline.cache(n,u)
 p=2+sum(x.size for x in sp)
 total=sum(int(support[k]["reposts"]) for k in range(-1,cap+1))
 sy=sum(float(support[k]["mean_outcome"])*int(support[k]["reposts"]) for k in range(-1,cap+1))
 assert total==expected
 beta=np.zeros(p);beta[0]=np.log(sy/total)
 checkpoint=ROOT/(name+"_fit.npz")
 if checkpoint.exists():
  z=np.load(checkpoint);beta=z["beta"]
 converged=False
 for iteration in range(60):
  result=stats(beta,heat,cap,sp)
  if result is None:raise ArithmeticError("Nonfinite initial PPML mean")
  H,score,ll,n=result
  assert n==expected
  inv,condition=inverse(H)
  step=inv@score
  scaled_score=float(np.max(np.abs(score)/np.sqrt(np.diag(H))))
  print(name,"iteration",iteration,"ll",ll,"score",scaled_score,"step",float(np.max(abs(step))),flush=True)
  if np.max(abs(step))<1e-4 and scaled_score<1e-4:
   converged=True;break
  alpha=1.
  while alpha>2**-20:
   trial=beta+alpha*step
   candidate=stats(trial,heat,cap,sp)
   if candidate is not None and candidate[2]>=ll-1e-7:
    break
   alpha/=2
  else:raise ArithmeticError("PPML line search failed")
  beta=trial
  np.savez(checkpoint,beta=beta)
  if alpha*np.max(abs(step))<1e-9:
   converged=True
   H,score,ll,n=candidate;inv,condition=inverse(H)
   break
 if not converged:raise ArithmeticError("PPML iteration limit")
 np.savez(ROOT/(name+"_solution.npz"),beta=beta,information_inverse=inv,score=scaled_score,condition=condition,iterations=iteration+1)
 print(name,"COEFFICIENTS_CONVERGED",flush=True)
 return
 # Empirical standardization factor and gradient, using the entire model sample.
 nh=sp[0].size
 time_sum=0.;time_grad=np.zeros(p);observed={}
 for _,a,X in chunks(heat,cap,sp):
  tx=X.copy();tx[:,1:1+nh]=0
  f=np.exp(tx@beta)
  time_sum+=f.sum();time_grad+=tx.T@f
  k=np.where(a[heat]>0,np.floor(np.log2(np.maximum(a[heat],1))),-1).astype(int)
  for b in np.unique(k):
   m=k==b;v=observed.setdefault(int(b),[0,0])
   v[0]+=int(m.sum());v[1]+=int(a["y"][m].sum())
 tf=time_sum/n;tg=time_grad/n
 meat=np.zeros((p,p));clusters=0
 for file in sorted(DATA.glob("???.parquet")):
  ids=np.unique(pq.read_table(file,columns=["oid"])["oid"].to_numpy())
  scores=np.zeros((len(ids),p))
  used=np.zeros(len(ids),bool)
  for _,a,X in chunks(heat,cap,sp,[file]):
   oi=a["oid"];starts=np.r_[0,np.flatnonzero(oi[1:]!=oi[:-1])+1]
   s=np.add.reduceat(X*(a["y"]-np.exp(X@beta))[:,None],starts,axis=0)
   at=np.searchsorted(ids,oi[starts]);scores[at]+=s;used[at]=True
  meat+=scores.T@scores;clusters+=int(used.sum())
 cov=(inv@meat@inv)*clusters/(clusters-1)*(n-1)/(n-p)
 def prediction(h):
  bv=np.zeros((len(h),p));bv[:,1:1+nh]=sp[0].basis(np.log1p(h));bv[:,-1]=(h==0)
  f=np.exp(bv@beta)
  mu=f*tf
  grad=f[:,None]*(tg[None,:]+tf*bv)
  return mu,grad
 curves=[]
 for k in range(-1,cap+1):
  h=0 if k==-1 else 2**k
  mu,grad=prediction(np.array([h]))
  mu=float(mu[0]);g=grad[0]
  se=np.sqrt(max(0,g@cov@g));ls=se/mu
  assert np.isfinite(mu) and mu>0
  oldcurve=next(r for r in read(OLD/"03_repost_counts"/(name+"_curve.csv")) if int(r["heat_bin"])==k)
  curves.append(dict(heat_bin=k,heat_lower=h,reposts=observed[k][0],
    unique_originals=int(support[k]["unique_originals"]),observed_mean=observed[k][1]/observed[k][0],
    adjusted_mean=mu,se=se,ci95_low=mu*np.exp(-Z*ls),ci95_high=mu*np.exp(Z*ls),
    old_adjusted_mean=float(oldcurve["adjusted_mean"])))
 effects=[]
 for label,lo,hi in (("rise",(2,5),(10,13)),("fall",(14,17),(18,20))):
  if hi[1]>cap:
   effects.append(dict(contrast=label,status="insufficient_support",difference=None,ci95_low=None,ci95_high=None,simultaneous95_low=None,simultaneous95_high=None))
   continue
  def band(b):
   h=np.expm1(np.linspace(np.log1p(2**b[0]),np.log1p(2**(b[1]+1)),300))
   mu,g=prediction(h)
   return mu.mean(),g.mean(0)
  x,gx=band(lo);y,gy=band(hi)
  effect=float(y-x);g=gy-gx;se=np.sqrt(max(0,g@cov@g))
  effects.append(dict(contrast=label,status="estimated",difference=effect,ci95_low=effect-Z*se,
       ci95_high=effect+Z*se,simultaneous95_low=effect-SIM*se,simultaneous95_high=effect+SIM*se))
 save(name+"_curve.csv",curves);save(name+"_effects.csv",effects)
 (ROOT/(name+"_status.json")).write_text(json.dumps(dict(converged=converged,n=n,unique_originals=clusters,
 cap=cap,iterations=iteration+1,scaled_score=scaled_score,condition=condition,coefficients=beta.tolist()),indent=2))
 print(name,"COMPLETE",curves[0],effects,flush=True)

if __name__=="__main__":
 pass
 if not (ROOT/"reposts_vs_h2_solution.npz").exists(): fit("h2",19,319243117)

