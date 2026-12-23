"""Matched neighborhood-occupation controls for the reconstructed SIR lattice.

All three conditions use the same original seed, candidate order, selected repost
source positions and random contact/healing/lottery arrays. Repost readout is
t=tau+40=50. The frozen-original control stops original proposals at tau while
leaving all original-owned nodes occupied in the shared layer.
"""
import argparse,csv,json,math,statistics
from collections import defaultdict
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
SIZE=30;N=SIZE*SIZE;GAMMA=.10;TAU=10;HORIZON=50;M=3;REPS=200;DISTANCE=5
GRID=np.round(np.linspace(0,1,21),2);BR=(.15,.30,.50);MASTER=20261110
NB=np.arange(N).reshape(SIZE,SIZE);PAD=np.pad(NB,1,constant_values=-1)
ADJ=np.stack([PAD[:-2,1:-1],PAD[2:,1:-1],PAD[1:-1,:-2],PAD[1:-1,2:]],axis=-1).reshape(N,4)
DEG=(ADJ>=0).sum(1)
Z=1.959963984540054

def save(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def priority_for(o,rng):
    v=np.arange(N)
    cand=v[(abs(v//SIZE-o//SIZE)+abs(v%SIZE-o%SIZE))>=DISTANCE]
    return rng.permutation(cand)

def proposals(active,kind,owner,contact,lottery,t,prob):
    if len(active)==0:return np.empty(0,dtype=np.int64),np.empty(0,dtype=np.int16),np.empty(0)
    dest=ADJ[active];safe=np.maximum(dest,0)
    accepted=(dest>=0)&(owner[safe]==0)&(contact[kind,t,active]<prob)
    row,slot=np.nonzero(accepted);src=active[row];key=lottery[kind,t,src,slot]
    return dest[row,slot],owner[src],key

def winners(owner,dest,labels,key):
    if len(dest)==0:return np.empty(0,dtype=np.int64)
    order=np.lexsort((key,dest));d=dest[order]
    win=order[np.r_[True,d[1:]!=d[:-1]]]
    assert np.all(owner[dest[win]]==0)
    owner[dest[win]]=labels[win]
    return dest[win]

def original_pre_tau(o,bo,noise):
    contact,heal,lottery=noise;a=np.zeros(N,dtype=np.int16);a[o]=1;active=np.array([o],dtype=np.int64)
    for t in range(TAU):
        d,l,k=proposals(active,0,a,contact,lottery,t,bo);new=winners(a,d,l,k)
        active=np.concatenate((active[heal[0,t,active]>=GAMMA],new))
    return a,active

def run_condition(o,sources,bo,br,condition,noise):
    contact,heal,lottery=noise;a=np.zeros(N,dtype=np.int16);a[o]=1
    b=a if condition!='independent' else np.zeros(N,dtype=np.int16)
    oa=np.array([o],dtype=np.int64);ra=np.empty(0,dtype=np.int64)
    for t in range(HORIZON):
        if t==TAU:
            ra=sources.copy()
            if condition=='frozen':oa=np.empty(0,dtype=np.int64)
            b[sources]=np.arange(2,2+len(sources))
        x=proposals(oa,0,a,contact,lottery,t,bo)
        y=proposals(ra,1,b,contact,lottery,t,br)
        if condition=='independent':
            on=winners(a,*x);rn=winners(b,*y)
        else:
            joined=[np.concatenate(v) for v in zip(x,y)];new=winners(a,*joined)
            on=new[a[new]==1];rn=new[a[new]>=2]
        oa=np.concatenate((oa[heal[0,t,oa]>=GAMMA],on))
        ra=np.concatenate((ra[heal[1,t,ra]>=GAMMA],rn))
    sizes=[int(np.count_nonzero(b==j)) for j in range(2,2+len(sources))]
    return sizes,int(np.count_nonzero(a==1)),int(np.count_nonzero(b>=2))

def interval(x):
    if len(x)<2:return statistics.mean(x) if x else None,None,None
    m=statistics.mean(x);h=Z*statistics.stdev(x)/math.sqrt(len(x));return m,m-h,m+h

def summarize(rows):
    by=defaultdict(list)
    for r in rows:by[(r['condition'],float(r['beta_r']),float(r['beta_o']))].append(r)
    out=[]
    for key,vals in sorted(by.items()):
        rep=defaultdict(list)
        for r in vals:rep[int(r['replicate'])].append(float(r['source_final_size']))
        rm=[statistics.mean(v) for v in rep.values()];m,lo,hi=interval(rm)
        out.append(dict(condition=key[0],beta_r=key[1],beta_o=key[2],read_step=50,repost_updates=40,
                        repeats=len(rm),source_rows=len(vals),nr_per_source_mean=m,ci95_low=lo,ci95_high=hi))
    save(ROOT/'condition_summary.csv',out)
    # Pair conditions for each source and paired replicate CI, stratified by common shared-pool occupancy group.
    idx={(r['replicate'],r['beta_r'],r['beta_o'],r['source_index'],r['condition']):r for r in rows}
    contrasts=[]
    for br in BR:
      for bo in GRID:
       for g in ('all','0','1','2+'):
        for a,b,label in [('shared','independent','shared_minus_independent'),('frozen','independent','frozen_minus_independent')]:
          repvals=defaultdict(list);source_d=[]
          for rep in range(REPS):
            for j in range(M):
              ra=idx[(rep,br,bo,j,a)];rb=idx[(rep,br,bo,j,b)]
              if g!='all' and ra['occupancy_group']!=g:continue
              d=float(ra['source_final_size'])-float(rb['source_final_size']);repvals[rep].append(d);source_d.append(d)
          rm=[statistics.mean(v) for v in repvals.values() if v]
          m,lo,hi=interval(rm)
          contrasts.append(dict(beta_r=br,beta_o=bo,occupancy_group=g,contrast=label,
             n_source_pairs=len(source_d),n_replicates=len(rm),mean_difference=m,ci95_low=lo,ci95_high=hi,
             interpretation='paired, replicate-level CI; descriptive unless interval excludes 0'))
    save(ROOT/'contrast_summary.csv',contrasts)
    # Occupancy-group means use replicate-level means, and continuous proportion slopes are exploratory.
    gr=[]
    for br in BR:
      for bo in GRID:
       for condition in ('shared','independent','frozen'):
        for g in ('0','1','2+'):
          vals=[r for r in rows if r['beta_r']==br and r['beta_o']==bo and r['condition']==condition and r['occupancy_group']==g]
          rr=defaultdict(list)
          for r in vals:rr[int(r['replicate'])].append(float(r['source_final_size']))
          rm=[statistics.mean(x) for x in rr.values() if x];m,lo,hi=interval(rm)
          gr.append(dict(beta_r=br,beta_o=bo,condition=condition,occupancy_group=g,n_source_rows=len(vals),n_replicates=len(rm),mean_source_size=m,ci95_low=lo,ci95_high=hi))
    save(ROOT/'occupancy_group_summary.csv',gr)
    slopes=[]
    for br in BR:
      for bo in GRID:
       for condition in ('shared','independent','frozen'):
        vals=[r for r in rows if r['beta_r']==br and r['beta_o']==bo and r['condition']==condition]
        ss=[]
        for rep in range(REPS):
          q=[r for r in vals if int(r['replicate'])==rep]
          x=np.array([float(r['nn_occupancy_proportion']) for r in q]);y=np.array([float(r['source_final_size']) for r in q])
          if len(q)>=2 and np.ptp(x)>0: ss.append(float(np.polyfit(x,y,1)[0]))
        m,lo,hi=interval(ss)
        slopes.append(dict(beta_r=br,beta_o=bo,condition=condition,n_replicates=len(ss),slope=m,ci95_low=lo,ci95_high=hi,interpretation='exploratory source-level slope aggregated over replicates; no multiplicity adjustment'))
    save(ROOT/'occupancy_slope_summary.csv',slopes)
    plot(contrasts)

def plot(contrasts):
    import matplotlib
    matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(13,4.8),sharey=True,layout='constrained')
    colors={'0':'#216b91','1':'#c47d2b','2+':'#9e3b45'}
    for ax,br in zip(axes,BR):
      for g in ('0','1','2+'):
       for contrast,style in [('shared_minus_independent','-'),('frozen_minus_independent','--')]:
        q=sorted([r for r in contrasts if r['beta_r']==br and r['occupancy_group']==g and r['contrast']==contrast],key=lambda r:r['beta_o'])
        x=np.asarray([r['beta_o'] for r in q],dtype=float);y=np.asarray([r['mean_difference'] for r in q],dtype=float);lo=np.asarray([r['ci95_low'] for r in q],dtype=float);hi=np.asarray([r['ci95_high'] for r in q],dtype=float)
        ax.plot(x,y,color=colors[g],ls=style,lw=1.4,label=f'{contrast.replace("_minus_independent","")} | {g}')
        ax.fill_between(x,lo,hi,color=colors[g],alpha=.08)
      ax.axhline(0,color='#444',lw=.8);ax.set(title=rf'$\beta_R={br:.2f}$',xlabel=r'$\beta_O$',xlim=(0,1));ax.grid(alpha=.18)
    axes[0].set_ylabel('Paired difference in final size per repost source')
    axes[0].legend(fontsize=7,ncol=2,loc='best');fig.suptitle('Neighborhood occupation controls | equal 40-step repost follow-up')
    fig.savefig(ROOT/'neighborhood_occupancy_contrasts.png',dpi=240);fig.savefig(ROOT/'neighborhood_occupancy_contrasts.pdf');plt.close(fig)

def main(args):
    ROOT.mkdir(exist_ok=True);rows=[]
    for rep in range(REPS):
      seed=int(np.random.SeedSequence([MASTER,rep]).generate_state(1,dtype=np.uint64)[0]);rng=np.random.default_rng(seed);o=int(rng.integers(N));priority=priority_for(o,rng);rng.integers(1,6)
      # Generate one common random schedule per replicate, as in the Figure 9
      # factorial runs; all beta conditions reuse these contact/heal/lottery draws.
      def noise(t):return (rng.random((2,t,N,4),dtype=np.float32),rng.random((2,t,N),dtype=np.float32),rng.random((2,t,N,4),dtype=np.float32))
      first=noise(40);extra=noise(10);noise50=tuple(np.concatenate((u,v),axis=1) for u,v in zip(first,extra))
      for br in BR:
       for bo in GRID:
        pre,_=original_pre_tau(o,bo,noise50);available=priority[pre[priority]==0];assert len(available)>=M
        sources=available[:M]
        for j,node in enumerate(sources):
          shell1=ADJ[node][ADJ[node]>=0];shell1=set(map(int,shell1));d12=set()
          for q in range(N):
            if q!=node and abs(q//SIZE-node//SIZE)+abs(q%SIZE-node%SIZE)<=2:d12.add(q)
          n1=sum(pre[q]==1 for q in shell1);n12=sum(pre[q]==1 for q in d12)
          prop=n1/len(shell1) if shell1 else 0.;group='0' if n1==0 else '1' if n1==1 else '2+'
          meta=dict(replicate=rep,rng_seed=seed,original_seed=o,source_index=j,source_position=node,beta_o=bo,beta_r=br,
                    tau=TAU,read_step=50,repost_updates=40,original_occupied_at_tau=int(np.count_nonzero(pre==1)),
                    nn_occupied_count=int(n1),nn_occupancy_proportion=prop,d12_occupied_count=int(n12),
                    d12_occupancy_proportion=n12/len(d12) if d12 else 0.,occupancy_group=group)
          for condition in ('shared','independent','frozen'):
            sizes,no,nr=run_condition(o,sources,bo,br,condition,noise50)
            row=dict(meta,condition=condition,source_final_size=sizes[j],nr_total=nr,nr_per_source=nr/M,
                     original_final_size=no,actual_m_started=M)
            # Independent layer's local occupancy is zero; shared/frozen retain the common pre-activation occupancy.
            row['condition_local_nn_occupied_count']=0 if condition=='independent' else int(n1)
            row['condition_local_d12_occupied_count']=0 if condition=='independent' else int(n12)
            rows.append(row)
      if rep%20==19:
        with (ROOT/'simulation_progress.log').open('a',encoding='utf8') as f:f.write(f'REPLICATE {rep+1}/{REPS}\n')
        print('NEIGHBOR_REP',rep+1,flush=True)
    save(ROOT/'neighborhood_source_trials.csv',rows);summarize(rows)
    (ROOT/'simulation_manifest.json').write_text(json.dumps(dict(reps=REPS,grid=[float(x) for x in GRID],beta_r=list(BR),gamma=GAMMA,tau=TAU,read_step=50,repost_updates=40,M=M,seed_master=MASTER,conditions=['shared','independent','frozen'],shared_source_positions=True,frozen_rule='original proposals stop at tau; all original-owned nodes remain occupied',neighbor_group='number of pre-tau original-owned Manhattan-distance-1 neighbors',n_source_rows=len(rows)),indent=2),encoding='utf8')

if __name__=='__main__':
 p=argparse.ArgumentParser();main(p.parse_args())
