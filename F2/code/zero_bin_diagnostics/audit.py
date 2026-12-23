import sys,json,csv
from pathlib import Path
OLD=Path('D:/weibo_april_filtered/f2_ppml_2026-12-17')
sys.path.insert(0,str(OLD))
import fit_ppml as f
import duckdb
import numpy as np
ROOT=Path(__file__).resolve().parent
c=duckdb.connect();c.execute("SET threads=2")
rows=c.execute("SELECT oid,y,delay,age FROM read_parquet(?) WHERE h2=0",[str(f.DATA/'*.parquet')]).fetchnumpy()
sp=f.model(19);z=np.load(OLD/'reposts_vs_h2_solution.npz');beta=z['beta']
X=f.design(sp,np.zeros(len(rows['y']),dtype=np.int64),rows['delay'],rows['age'])
mu=np.exp(X@beta)
result=dict(n=len(mu),originals=len(np.unique(rows['oid'])),sum_y=int(rows['y'].sum()),observed_mean=float(rows['y'].mean()),own_fitted_mean=float(mu.mean()),standardized_mean=0.0047148356220178215,heat_basis_max=float(abs(X[:,1:1+sp[0].size]).max()),all_finite=bool(np.isfinite(mu).all()))
for key in ('delay','age'):
 result[key+'_hours_quantiles']=dict(zip(['min','q25','median','q75','q95','max'],(np.quantile(rows[key],[0,.25,.5,.75,.95,1])/3600).tolist()))
np.savez(ROOT/'zero_internal.npz',**rows,mu=mu)
(ROOT/'initial_audit.json').write_text(json.dumps(result,indent=2),encoding='utf8')
print(json.dumps(result,indent=2),flush=True)
