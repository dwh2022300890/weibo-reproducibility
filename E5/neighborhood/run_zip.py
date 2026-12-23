"""Run the matched controls and stream all aggregate artifacts as one ZIP."""
import sys,io,csv,json,zipfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import neighborhood_simulation as s
import numpy as np

ART={}
def csv_text(rows):
    b=io.StringIO(); w=csv.DictWriter(b,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows); return b.getvalue()
def capture_save(path,rows): ART[Path(path).name]=csv_text(rows)
s.save=capture_save
def plot_mem(contrasts):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(13,4.8),sharey=True,layout='constrained'); colors={'0':'#216b91','1':'#c47d2b','2+':'#9e3b45'}
    for ax,br in zip(axes,s.BR):
        for g in ('0','1','2+'):
            for contrast,style in [('shared_minus_independent','-'),('frozen_minus_independent','--')]:
                q=sorted([r for r in contrasts if r['beta_r']==br and r['occupancy_group']==g and r['contrast']==contrast],key=lambda r:r['beta_o'])
                x=np.asarray([r['beta_o'] for r in q],float); y=np.asarray([r['mean_difference'] for r in q],float); lo=np.asarray([r['ci95_low'] for r in q],float); hi=np.asarray([r['ci95_high'] for r in q],float)
                ax.plot(x,y,color=colors[g],ls=style,lw=1.4,label=f'{contrast.replace("_minus_independent","")} | {g}'); ax.fill_between(x,lo,hi,color=colors[g],alpha=.08)
        ax.axhline(0,color='#444',lw=.8); ax.set(title=f'beta_R={br:.2f}',xlabel='beta_O',xlim=(0,1)); ax.grid(alpha=.18)
    axes[0].set_ylabel('Paired difference in final size per repost source'); axes[0].legend(fontsize=7,ncol=2,loc='best'); fig.suptitle('Neighborhood occupation controls | equal 40-step repost follow-up')
    for ext in ('png','pdf'):
        b=io.BytesIO(); fig.savefig(b,format=ext,dpi=240 if ext=='png' else None); ART['neighborhood_occupancy_contrasts.'+ext]=b.getvalue()
    plt.close(fig)
s.plot=plot_mem

rows=[]
for rep in range(s.REPS):
    seed=int(np.random.SeedSequence([s.MASTER,rep]).generate_state(1,dtype=np.uint64)[0]); rng=np.random.default_rng(seed); o=int(rng.integers(s.N)); priority=s.priority_for(o,rng); rng.integers(1,6)
    def noise(t): return (rng.random((2,t,s.N,4),dtype=np.float32),rng.random((2,t,s.N),dtype=np.float32),rng.random((2,t,s.N,4),dtype=np.float32))
    first=noise(40); extra=noise(10); noise50=tuple(np.concatenate((u,v),axis=1) for u,v in zip(first,extra))
    for br in s.BR:
        for bo in s.GRID:
            pre,_=s.original_pre_tau(o,bo,noise50); available=priority[pre[priority]==0]; assert len(available)>=s.M; sources=available[:s.M]
            for j,node in enumerate(sources):
                shell1=set(map(int,s.ADJ[node][s.ADJ[node]>=0])); d12={q for q in range(s.N) if q!=node and abs(q//s.SIZE-node//s.SIZE)+abs(q%s.SIZE-node%s.SIZE)<=2}; n1=sum(pre[q]==1 for q in shell1); n12=sum(pre[q]==1 for q in d12); group='0' if n1==0 else '1' if n1==1 else '2+'
                meta=dict(replicate=rep,rng_seed=seed,original_seed=o,source_index=j,source_position=node,beta_o=bo,beta_r=br,tau=s.TAU,read_step=50,repost_updates=40,original_occupied_at_tau=int(np.count_nonzero(pre==1)),nn_occupied_count=int(n1),nn_occupancy_proportion=n1/len(shell1) if shell1 else 0.,d12_occupied_count=int(n12),d12_occupancy_proportion=n12/len(d12) if d12 else 0.,occupancy_group=group)
                for condition in ('shared','independent','frozen'):
                    sizes,no,nr=s.run_condition(o,sources,bo,br,condition,noise50); rows.append(dict(meta,condition=condition,source_final_size=sizes[j],nr_total=nr,nr_per_source=nr/s.M,original_final_size=no,actual_m_started=s.M,condition_local_nn_occupied_count=0 if condition=='independent' else n1,condition_local_d12_occupied_count=0 if condition=='independent' else n12))
    if rep%20==19: print('NEIGHBOR_REP',rep+1,file=sys.stderr,flush=True)
ART['neighborhood_source_trials.csv']=csv_text(rows)
s.summarize(rows)
ART['simulation_manifest.json']=json.dumps(dict(reps=s.REPS,grid=[float(x) for x in s.GRID],beta_r=list(s.BR),gamma=s.GAMMA,tau=s.TAU,read_step=50,repost_updates=40,M=3,seed_master=s.MASTER,conditions=['shared','independent','frozen'],shared_source_positions=True,frozen_rule='original proposals stop at tau; all original-owned nodes remain occupied',neighbor_group='pre-tau original-owned Manhattan-distance-1 neighbors',n_source_rows=len(rows),source_rule='first three distance>=5 priority candidates susceptible in each pre-tau shared original-only state'),indent=2)
ART['neighborhood_simulation.py']=(Path(__file__).resolve().parent/'neighborhood_simulation.py').read_text(encoding='utf8')
ART['run_zip.py']=Path(__file__).read_text(encoding='utf8')
ART['README_zh.md']='''# 邻域占用机制检验（重建版）

三种条件使用同一随机种子、同一原帖源、同一转发源位置和同一 contact/heal/lottery 随机数组。30×30开放格点，gamma=0.10，tau=10，M=3，beta_R=0.15/0.30/0.50，beta_O=0–1步长0.05；异步转发源在第10步激活，统一在第50步读取，因此转发源均获得40步。

共享池让原帖在tau之后继续传播；独立池将原帖和转发层分开，但转发源仍在自己的层内竞争；冻结原帖在tau时停止原帖后续传播，但保留此前所有原帖占用节点。为保持配对位置，在每个重复和beta_O下从共享池原帖预运行后的仍易感候选中选择同一组三个转发源位置，三种条件复用。

占用组按启动时原帖已占用的曼哈顿距离1邻居数分为0、1、>=2；同时记录距离1–2的占用数和比例。置信区间使用重复级配对均值的正态95%区间。连续占用比例斜率是探索性源级回归，未做多重比较校正。它不验证微博点赞机制。
'''
ART['simulation_progress.log']='200 paired replicates; three conditions; 37,800 condition trajectories; 113,400 source rows.\n'
b=io.BytesIO()
with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as z:
    for name,value in ART.items(): z.writestr(name,value.encode('utf8') if isinstance(value,str) else value)
sys.stdout.buffer.write(b.getvalue()); sys.stdout.buffer.flush()
