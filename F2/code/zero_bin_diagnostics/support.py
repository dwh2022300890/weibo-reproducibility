import sys,json
from pathlib import Path
sys.path.insert(0,'D:/weibo_april_filtered/f2_ppml_2026-12-17')
import fit_ppml as f
import duckdb
root=Path(__file__).resolve().parent
c=duckdb.connect();c.execute('SET threads=2')
p=str(f.DATA/'*.parquet')
c.execute("CREATE VIEW dat AS SELECT *, floor(log2(1+delay/3600.0))::INT dcell, floor(log2(1+age/3600.0))::INT acell FROM read_parquet('"+p+"') WHERE h2>=0 AND h2<1048576")
out={}
for label,where in [('whole','TRUE'),('zero','h2=0')]:
 q=c.execute('SELECT count(*), count(*) FILTER(WHERE y=0), count(*) FILTER(WHERE y<0 OR delay<0 OR age<0), approx_quantile(delay/3600.0,[0,.25,.5,.75,.95,1]),approx_quantile(age/3600.0,[0,.25,.5,.75,.95,1]) FROM dat WHERE '+where).fetchone()
 out[label]=dict(n=q[0],zero_outcome=q[1],negative=q[2],delay_hours=q[3],age_hours=q[4])
cells=c.execute('WITH cells AS (SELECT dcell,acell,count(*) n,count(*) FILTER(WHERE h2=0) nz FROM dat GROUP BY 1,2) SELECT sum(n),sum(n) FILTER(WHERE nz=0),sum(n) FILTER(WHERE nz<30),count(*),count(*) FILTER(WHERE nz=0) FROM cells').fetchone()
out['coarse_joint_support']=dict(total=cells[0],records_in_cells_no_zero_sample=cells[1],records_in_cells_under30_zero_sample=cells[2],cells=cells[3],empty_zero_cells=cells[4],definition='floor(log2(1+delay_hours)) x floor(log2(1+age_hours)); diagnostic only')
(root/'time_support.json').write_text(json.dumps(out,indent=2),encoding='utf8')
print(json.dumps(out,indent=2))

