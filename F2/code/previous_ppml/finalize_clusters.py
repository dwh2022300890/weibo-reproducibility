"""Isolate each cluster shard to bound process memory; assemble full-data inference."""
import subprocess,sys,inspect,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fit_ppml as f
import numpy as np
for heat,cap,n in (("h",20,315992251),("h2",19,319243117)):
 name="reposts_vs_"+heat
 while not (f.ROOT/(name+"_solution.npz")).exists():
  time.sleep(10)
 for k in range(128):
  dest=f.ROOT/"cluster_parts"/heat/f"{k:03}.npz"
  if not dest.exists():
   for attempt in range(4):
    run=subprocess.run([sys.executable,str(f.ROOT/"cluster_worker.py"),heat,str(k)])
    if run.returncode==0:break
   else:raise RuntimeError(f"Shard failed {heat} {k}")
  if k%8==7:print("CLUSTER_SHARDS",heat,k+1,flush=True)
 source=inspect.getsource(f.fit)
 start=source.index(" total=sum(")
 end=source.index(" # Empirical standardization")
 source=source[:start]+''' z=np.load(ROOT/(name+"_solution.npz"))
 beta=z["beta"];inv=z["information_inverse"];scaled_score=float(z["score"]);condition=float(z["condition"])
 iteration=int(z["iterations"])-1;converged=True;n=expected
'''+source[end:]
 start=source.index(" # Empirical standardization")
 end=source.index(" cov=",start)
 source=source[:start]+''' nh=sp[0].size
 meat=np.zeros((p,p));clusters=0;time_sum=0.;time_grad=np.zeros(p)
 obs=np.zeros((cap+2,2),dtype=np.int64)
 for k in range(128):
  z=np.load(ROOT/"cluster_parts"/heat/f"{k:03}.npz")
  meat+=z["meat"];clusters+=int(z["clusters"]);time_sum+=float(z["time_sum"]);time_grad+=z["time_grad"];obs+=z["observed"]
 assert int(obs[:,0].sum())==expected
 observed={k-1:obs[k] for k in range(cap+2)}
 tf=time_sum/n;tg=time_grad/n
'''+source[end:]
 namespace=dict(vars(f))
 exec(source,namespace)
 namespace["fit"](heat,cap,n)
deliver_script = f.ROOT / "deliver.py"
if deliver_script.is_file():
    subprocess.run([sys.executable, str(deliver_script)], check=True)
else:
    print("Optional historical export skipped: deliver.py is not present. "
          "Cluster summaries, curves, and confidence intervals are complete.", flush=True)

