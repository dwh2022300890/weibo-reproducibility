"""Summaries and replicate-clustered uncertainty for the neighborhood experiment."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BRS = (0.15, 0.30, 0.50)
OUTCOMES = ('shared', 'independent', 'frozen', 'shared_minus_independent',
            'frozen_minus_independent', 'shared_minus_frozen')

def write(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def means_ci(y, rep, rng):
    # Bootstrap whole replicates, retaining every corresponding source and parameter point.
    n = int(rep.max()) + 1
    cnt = np.bincount(rep, minlength=n)
    sums = np.array([np.bincount(rep, weights=col, minlength=n) for col in y.T]).T
    w = rng.multinomial(n, [1/n]*n, size=5000)
    denomin = w @ cnt
    boot = (w[denomin > 0] @ sums) / denomin[denomin > 0, None]
    return y.mean(0), np.quantile(boot, [.025,.975], axis=0)

def residualize(a, f):
    count = np.bincount(f)
    for col in a.T:
        by_group = np.zeros(len(count), dtype=float)
        np.divide(np.bincount(f, weights=col), count, out=by_group, where=count>0)
        col -= by_group[f]
    return a

def regression(a, y, f, rep):
    x = residualize(a.copy(), f)
    yy = residualize(y.copy(), f)
    assert np.linalg.matrix_rank(x) == x.shape[1]
    xx = np.linalg.inv(x.T @ x)
    beta = xx @ x.T @ yy
    resid = yy-x @ beta
    cnt = len(np.unique(rep))
    sc = np.zeros((int(rep.max())+1, x.shape[1], y.shape[1]))
    np.add.at(sc, rep, x[:,:,None] * resid[:,None,:])
    # Use whole-replicate clusters; conservative finite-sample adjustment
    # counts the absorbed fixed effects in the residual degrees of freedom.
    dof = len(y) - x.shape[1] - len(np.unique(f))
    assert dof > 0
    adj = cnt/(cnt-1) * (len(y)-1)/dof
    se = (adj * np.sum((sc[:, :, :] * xx[0,None,:,None]).sum(1)**2, axis=0))**.5
    dd = t.ppf(.975, cnt-1)*se
    return beta[0], beta[0]-dd, beta[0]+dd

def verify(a, archived_path):
    first = a[a['replicate'] < 100]
    mappings = {}
    with open(archived_path, encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            if row['mode']=='factorial' and row['pool']=='shared' and row['tau']=='10':
                choices = row['repost_sizes'].split(';')
                key = int(row['replicate']),float(row['beta_o']),float(row['beta_r'])
                mappings[key] = (int(row['original_seed']),int(row['original_before_activation']),list(map(int,choices)))
    assert len(mappings)==6300 and len(first)==18900
    for x in first:
        k = int(x['replicate']),float(x['beta_o']),float(x['beta_r'])
        o, before, choices = mappings[k]
        assert int(x['original_seed'])==o
        assert x['original_nodes_at_tau']==before
        assert x['archived_step40_repost_size']==choices[int(x['source'])-1]
    return len(mappings)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--archived',type=Path)
    args=p.parse_args()
    a=np.genfromtxt(args.input,delimiter=',',names=True)
    reps=np.unique(a['replicate']).astype(int)
    assert np.array_equal(reps,np.arange(len(reps)))
    assert len(a)==len(reps)*3*21*3
    if args.archived:
        print('Archived step-40 matched settings:', verify(a,args.archived))
    rng=np.random.default_rng(909)
    bin_rows=[]; slope_rows=[]; setting_rows=[]
    for br in BRS:
        d=a[a['beta_r']==br]
        s,i,f=[d[k] for k in ('shared_repost_size','independent_same_seed_repost_size','frozen_original_repost_size')]
        rep=d['replicate'].astype(int)
        y=np.array([s,i,f,s-i,f-i,s-f]).T
        for key,den in [('occupied_neighbors','degree'),('occupied_radius2','neighborhood2_size')]:
            n=d[key].astype(int)
            for cl, mask in [('0',n==0),('1',n==1),('2+',n>=2)]:
                if not np.any(mask):
                    continue
                mu, qs=means_ci(y[mask],rep[mask],rng)
                for j,name in enumerate(OUTCOMES):
                    bin_rows.append(dict(beta_r=br,neighborhood=key,occupied_bin=cl,
                                         outcome=name,n_sources=int(mask.sum()),
                                         replicates=len(np.unique(rep[mask])),
                                         mean=mu[j],ci_low=qs[0,j],ci_high=qs[1,j]))
            x=np.column_stack((10*d[key]/d[den],d['degree'],
                               d['distance_to_original'],d['min_repost_seed_distance']))
            bo=np.rint(20*d['beta_o']).astype(int)
            for model, group_ids in [('same_beta_o',bo),('same_run',21*rep+bo)]:
                b,lo,hi=regression(x,y,group_ids,rep)
                for j,name in enumerate(OUTCOMES):
                    slope_rows.append(dict(beta_r=br,neighborhood=key,controls=model,
                                           outcome=name,change_per_10pp=b[j],ci_low=lo[j],ci_high=hi[j],
                                           n_sources=len(d),replicates=len(reps)))
        for bo in np.unique(d['beta_o']):
            take=d['beta_o']==bo
            mu,qs=means_ci(y[take],rep[take],rng)
            for j,name in enumerate(OUTCOMES):
                setting_rows.append(dict(beta_r=br,beta_o=bo,outcome=name,mean=mu[j],ci_low=qs[0,j],ci_high=qs[1,j],
                                         n_sources=int(take.sum()),mean_occupied_fraction=np.mean(d['occupied_neighbors'][take]/d['degree'][take]),
                                         mean_original_before_activation=np.mean(d['original_nodes_at_tau'][take])))
    for n, rows in [('occupancy_bins',bin_rows),('occupancy_slopes',slope_rows),('parameter_sweep',setting_rows)]:
        write(args.output/(n+'.csv'), rows)
    fig,axs=plt.subplots(1,3,figsize=(11.2,3.7),sharey=True,layout='constrained')
    for ax,br in zip(axs,BRS):
        for name, lab, color, xshift in [
            ('shared_minus_independent','Original continues','tab:blue',-.08),
            ('frozen_minus_independent','Original stops at activation','tab:orange',.08)]:
            rows=[r for r in bin_rows if r['beta_r']==br and r['outcome']==name and r['neighborhood']=='occupied_neighbors']
            yy=np.array([z['mean'] for z in rows])
            low=np.array([z['ci_low'] for z in rows]); high=np.array([z['ci_high'] for z in rows])
            ax.errorbar(np.arange(len(rows))+xshift, yy, yerr=np.array([yy-low,high-yy]), fmt='o-',capsize=3,color=color,label=lab)
        ax.axhline(0,color='0.55',lw=.8)
        ax.grid(axis='y', alpha=.2)
        ax.set_xticks(range(3),['0','1','≥2'])
        ax.set_title(rf'$\beta_R={br:.2f}$')
        ax.set_xlabel('Neighbors already reached by original')
    axs[0].set_ylabel('Difference vs. separate pool\n(nodes per repost source)')
    axs[0].legend(loc='lower left',fontsize=8)
    fig.savefig(args.output/'occupancy_paired.png',dpi=220)
    print('Summaries generated for',len(a),'paired source records and',len(reps),'replicates')

if __name__=='__main__':
    main()
