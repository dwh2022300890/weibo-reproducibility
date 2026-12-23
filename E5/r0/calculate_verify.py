"""Discrete SIR transmissibility and explicitly approximate early-spread indices.
Run: python calculate_verify.py --edge-trials 200000 --code-trials 2000
Requires NumPy; uses only archived synthetic simulation code, no Weibo data.
"""
import argparse,csv,hashlib,importlib.util,json,math,shutil,sys,zipfile
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'figure9'
def save(name,rows):
 with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def load_module(path):
 spec=importlib.util.spec_from_file_location('reference_sir',path)
 mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod
def trans(b,g=.1,H=None):
 q=(1-b)*(1-g)
 return b/(1-q)*(1 if H is None else 1-q**H)
def wilson(k,n,z=1.959963984540054):
 p=k/n;a=1+z*z/n;c=(p+z*z/(2*n))/a;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/a
 return c-h,c+h
def run(args):
 archived=ROOT/'reference_simulate.py'
 if not archived.exists():shutil.copy2(SOURCE/'simulate.py',archived)
 s=load_module(archived)
 assert s.SIZE==30 and s.N==900 and s.GAMMA==.1
 degree=(s.ADJ>=0).sum(1);u,v=np.nonzero(s.ADJ>=0);v=s.ADJ[u,v]
 edge_map={(int(a),int(b)):i for i,(a,b) in enumerate(zip(u,v))}
 reverse=np.array([edge_map[int(b),int(a)] for a,b in zip(u,v)])
 def B(x):return np.bincount(u,weights=x,minlength=900)[v]-x[reverse]
 x=np.ones(len(u));x/=np.linalg.norm(x)
 for iteration in range(20000):
  y=x+B(x);y/=np.linalg.norm(y)
  if np.linalg.norm(x-y)<1e-13:x=y;break
  x=y
 rho=float(x@B(x));residual=float(np.linalg.norm(B(x)-rho*x))
 assert residual<1e-10
 mean_degree=float(degree.mean());excess=float((degree*(degree-1)).sum()/degree.sum())
 net=dict(nodes=900,undirected_edges=len(u)//2,directed_edges=len(u),degree2=int(sum(degree==2)),degree3=int(sum(degree==3)),degree4=int(sum(degree==4)),mean_degree=mean_degree,degree_excess=excess,nonbacktracking_rho=rho,eigen_residual=residual,power_iterations=iteration+1,gamma=.1,beta_at_Rnb_one=.1/(rho-1+.1),beta_at_Rdegree_one=.1/(excess-1+.1),interpretation='R0_NB and R0_degree are branching approximations, not an exact finite-lattice threshold')
 (ROOT/'network_metrics.json').write_text(json.dumps(net,indent=2),encoding='utf8')
 def row(label,b):
  t=trans(b)
  return dict(source=label,beta=b,gamma=.1,T_edge_infinite=t,T_edge_H30=trans(b,H=30),T_edge_H40=trans(b,H=40),mean_seed_potential_secondary=mean_degree*t,R0_degree_approx=excess*t,R0_nonbacktracking_approx=rho*t,interior_secondary_approx=3*t,naive_beta_over_gamma_NOT_network_R0=b/.1)
 rows=[row('original',round(k*.05,2)) for k in range(21)]+[row('repost',b) for b in (.15,.3,.5)]
 save('R0_parameter_values.csv',rows)
 save('figure9_parameter_pairs.csv',[dict(beta_o=round(k*.05,2),beta_r=br,T_o=trans(k*.05),T_r=trans(br),R0_O_NB_approx=rho*trans(k*.05),R0_R_NB_approx=rho*trans(br)) for br in (.15,.3,.5) for k in range(21)])
 rng=np.random.default_rng(args.seed);checks=[]
 for b in sorted(set([round(k*.05,2) for k in range(21)]+[.15,.3,.5])):
  active=np.ones(args.edge_trials,dtype=bool);success=np.zeros(args.edge_trials,dtype=bool);first=np.zeros(args.edge_trials,dtype=int)
  t=0
  while active.any():
   t+=1;idx=np.flatnonzero(active);contact=rng.random(len(idx))<b;heal=rng.random(len(idx))<.1
   hit=idx[contact];success[hit]=True;first[hit]=t
   active[idx[contact|heal]]=False
  k=int(success.sum());lo,hi=wilson(k,args.edge_trials)
  checks.append(dict(beta=b,trials=args.edge_trials,success=k,estimate=k/args.edge_trials,theory=trans(b),ci95_low=lo,ci95_high=hi,theory_inside_pointwise95=lo-1e-15<=trans(b)<=hi,error=k/args.edge_trials-trans(b),estimate_H30=float(np.mean((first>0)&(first<=30))),theory_H30=trans(b,H=30),estimate_H40=float(np.mean((first>0)&(first<=40))),theory_H40=trans(b,H=40)))
 save('single_edge_monte_carlo.csv',checks)
 # Execute the actual case() function on a two-node independent layer.
 # The unrelated zero-beta repost seed lives only in the separate repost layer.
 s.N=2;s.ADJ=np.array([[1,-1,-1,-1],[0,-1,-1,-1]]);s.T=120
 checks=[]
 for b in (0,.15,.3,.5,1):
  k=0
  for _ in range(args.code_trials):
   noise=(rng.random((2,s.T,2,4)),rng.random((2,s.T,2)),rng.random((2,s.T,2,4)))
   z=s.case(0,np.array([1]),1,0,False,'replace',b,0,noise)
   k+=int(z['no']==2)
  lo,hi=wilson(k,args.code_trials)
  checks.append(dict(beta=b,trials=args.code_trials,estimate=k/args.code_trials,theory_H120=trans(b,H=120),ci95_low=lo,ci95_high=hi,error=k/args.code_trials-trans(b,H=120)))
 save('actual_case_single_edge_check.csv',checks)
 # Deterministic tests of update order and across-step attempts, actual code.
 s.N=3;s.ADJ=np.array([[1,-1,-1,-1],[0,2,-1,-1],[1,-1,-1,-1]])
 def case(H,contact,heal,bo=1):
  s.T=H;return s.case(0,np.array([2]),1,0,False,'replace',bo,0,(contact,heal,np.zeros_like(contact)))
 z1=case(1,np.zeros((2,1,3,4)),np.zeros((2,1,3)))
 z2=case(2,np.zeros((2,2,3,4)),np.zeros((2,2,3)))
 assert z1['no']==2 and z2['no']==3 # source transmits even on recovery step; child waits.
 contact=np.ones((2,2,3,4));contact[:,1]=0
 z3=case(2,contact,np.ones((2,2,3)),.5)
 assert z3['no']==2 # failed first attempt retried on next update.
 (ROOT/'verification.json').write_text(json.dumps(dict(source_transmits_on_recovery_step=True,new_infection_waits_until_next_update=True,failed_contact_can_retry_next_step=True,edge_monte_carlo_seed=args.seed,edge_trials=args.edge_trials,actual_code_trials_per_beta=args.code_trials,actual_code_horizon=120,all_deterministic_tests_passed=True),indent=2),encoding='utf8')
 # Trace Figure 9 summary back to saved trials; no new full-network runs.
 summary=list(csv.DictReader((SOURCE/'mechanism_summary.csv').open(encoding='utf-8-sig')))
 groups={}
 for r in csv.DictReader((SOURCE/'mechanism_trials.csv').open(encoding='utf-8-sig')):
  if r['mode']=='factorial':groups.setdefault((r['pool'],int(r['tau']),float(r['beta_r']),float(r['beta_o'])),[]).append(r)
 for r in summary:
  if r['mode']!='factorial':continue
  a=groups[r['pool'],int(r['tau']),float(r['beta_r']),float(r['beta_o'])]
  assert len(a)==100 and all(int(z['m_started'])==3 for z in a)
  assert math.isclose(np.mean([float(z['nr_per_started']) for z in a]),float(r['nr_per_started_mean']),abs_tol=1e-10)
 provenance=[]
 paths=[SOURCE/'simulate.py',SOURCE/'mechanism_trials.csv',SOURCE/'mechanism_summary.csv',Path('C:/Users/Administrator/Documents/Codex/2026-11-10/zhe/work/weibo_main_fig9.py'),Path('C:/Users/Administrator/Documents/Codex/2026-11-10/zhe/outputs/Supplementary_Materials_Reordered_GitHub.docx'),Path('D:/weibo_april_filtered/sir_equal_repost_duration_2026-11-10/simulate.py')]
 for p in paths:
  if p.exists():provenance.append(dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
 save('source_provenance.csv',provenance)
 print(json.dumps(net,indent=2),flush=True)
 print('Verified source rules, 252 Figure 9 factorial cells, parameter tables and single-edge Monte Carlo.',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--edge-trials',type=int,default=200000);p.add_argument('--code-trials',type=int,default=2000);p.add_argument('--seed',type=int,default=20261218);run(p.parse_args())
