"""Standalone Figure 3(a) plot from aggregate CSV only; requires Matplotlib."""
import argparse,csv,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter,LogLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
def main(root):
 with (root/'figure3a_bins.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
 assert sum(int(r['users']) for r in rows)==28632884
 colors={'low':'#5687ad','middle':'#51a38c','high':'#b68b58'}
 n=len(rows);x=list(range(n))
 fig,ax=plt.subplots(figsize=(12,5.6),layout='constrained')
 ax.bar(x,[int(r['users']) if int(r['users'])>0 else math.nan for r in rows],width=.76,
        color=[colors[r['group']] for r in rows],edgecolor='white',linewidth=.6,zorder=3)
 ax.set_yscale('log');ax.set_ylim(.65,4e7)
 ax.set_xlim(-.65,n-.35)
 ax.set_xticks(x,[r['posts_label'] for r in rows],rotation=40,ha='right')
 ax.set_xlabel('Distinct posts observed per user in April 2023 (original posts + reposts)')
 ax.set_ylabel('Number of users (log scale)')
 ax.grid(axis='y',which='major',alpha=.2,zorder=0)
 ax.yaxis.set_major_locator(LogLocator(base=10,numticks=9))
 ax.spines['top'].set_visible(False)
 right=ax.twinx()
 means=[float(r['mean_user_originality']) if r['mean_user_originality'] else math.nan for r in rows]
 right.plot(x,means,'o-',color='#923c45',lw=1.8,markersize=4.8,label='Mean originality ratio (equal weight per user)',zorder=5)
 right.set_ylim(0,1.02);right.yaxis.set_major_formatter(PercentFormatter(xmax=1));right.set_ylabel('Mean originality ratio per user')
 right.spines['top'].set_visible(False)
 for boundary,text in [(2.5,'4 posts'),(6.5,'64 posts')]:
  ax.axvline(boundary,color='#414141',ls='--',lw=1.1,zorder=4)
  ax.text(boundary+.09,.88,text,transform=ax.get_xaxis_transform(),fontsize=9,color='#414141')
 for left,end,label,key in [(-.5,2.5,'Low activity','low'),(2.5,6.5,'Medium activity','middle'),(6.5,n-.5,'High activity','high')]:
  ax.text((left+end)/2,1.025,label,transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontsize=11,color=colors[key],weight='bold')
 ax.set_title('(a) Users and originality by observed posting activity',loc='left',pad=34,fontsize=13)
 legend=[Patch(facecolor='#7b929c',label='Users per interval'),Line2D([0],[0],color='#923c45',marker='o',label='Mean originality ratio (users equally weighted)')]
 fig.legend(handles=legend,loc='outside lower center',ncol=2,frameon=False,fontsize=9)
 fig.savefig(root/'figure3a_april_review.png',dpi=300)
 fig.savefig(root/'figure3a_april_review.pdf')
 plt.close(fig)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--directory',type=Path,default=Path(__file__).resolve().parent);main(p.parse_args().directory)
