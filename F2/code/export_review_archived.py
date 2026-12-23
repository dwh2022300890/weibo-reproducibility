"""Export aggregate-only F.2 review version; never modifies source results."""
import os,csv,json,shutil,sys,zipfile,math
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
ROOT=Path(__file__).resolve().parent
BASE=Path('D:/weibo_april_filtered/f2_ppml_2026-12-17')
AUDIT=Path('D:/weibo_april_filtered/f2_zero_bin_audit_2026-12-17')
NEW=AUDIT/'sensitivity'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for heat,n,folder in [('h',315992251,BASE),('h2',319243117,NEW)]:
 s=json.loads((folder/f'reposts_vs_{heat}_status.json').read_text())
 assert s['converged'] and s['n']==n
 curve=read(folder/f'reposts_vs_{heat}_curve.csv')
 assert sum(int(r['reposts']) for r in curve)==n
 assert all(math.isfinite(float(r['adjusted_mean'])) and float(r['adjusted_mean'])>0 for r in curve)

shutil.copy2(BASE/'reposts_vs_h_curve.csv',ROOT/'r_zhan_ppml_curve_unchanged.csv')
shutil.copy2(BASE/'reposts_vs_h_effects.csv',ROOT/'r_zhan_ppml_effects_unchanged.csv')
positive=[dict(**r,prediction_population='full h2 model sample time distribution',weighting='equal repost weights',heat_evaluation='bin lower boundary; not within-bin heat average') for r in read(NEW/'reposts_vs_h2_curve.csv') if int(r['heat_bin'])>=0]
save('r_zhuan_positive_standardized_curve.csv',positive)
zero=read(AUDIT/'zero_comparison.csv')[-1]
zero=dict(heat='r_zhuan',heat_value=0,reposts=15034,unique_originals=11012,observed_mean=zero['observed_mean'],own_time_fitted_mean=zero['fitted_mean'],own_time_ci95_low=zero['ci95_low'],own_time_ci95_high=zero['ci95_high'],prediction_population='actual zero-bin records with their own delay and age',weighting='equal repost weights')
save('r_zhuan_zero_own_time.csv',[zero])
diagnostic=read(NEW/'reposts_vs_h2_curve.csv')[0]
save('r_zhuan_zero_standardized_diagnostic_only.csv',[dict(**diagnostic,interpretation='Not a reliable actual zero-bin mean; incomplete common time support')])
shutil.copy2(NEW/'reposts_vs_h2_effects.csv',ROOT/'r_zhuan_zero_indicator_effects.csv')
table=read(BASE/'table_F2.csv')
new_effect={r['contrast']:r for r in read(NEW/'reposts_vs_h2_effects.csv')}
for r in table:
 r['previous_ppml_difference']=r['ppml_difference']
 r['previous_ppml_simultaneous95_low']=r['ppml_simultaneous95_low']
 r['previous_ppml_simultaneous95_high']=r['ppml_simultaneous95_high']
 r['model']='PPML unchanged' if r['heat']=='r_zhan' else 'PPML plus I(r_zhuan=0)'
 r['prediction_population']='full model sample time distribution; equal repost weights'
 r['comparison_intervals']='k2–5 vs k10–13' if r['contrast']=='rise' else 'k14–17 vs k18–20'
 if r['heat']=='r_zhuan':
  e=new_effect[r['contrast']];r['ppml_status']=e['status']
  for key in ['difference','simultaneous95_low','simultaneous95_high']:r['ppml_'+key]=e[key]
save('table_F2_review.csv',table)
md=['# 表 F2（待核对版本）','','单位：进一步转发数／转发帖。区间为两项比较的同时95%区间。','','| 热度变量 | 比较 | 当前 PPML 差值 | 同时95%区间 | 状态 |','|---|---|---:|---|---|']
for r in table:
 ok=r['ppml_status']=='estimated'
 effect=f"{float(r['ppml_difference']):+.6f}" if ok else '—'
 ci=f"[{float(r['ppml_simultaneous95_low']):.6f}, {float(r['ppml_simultaneous95_high']):.6f}]" if ok else '—'
 md.append(f"| {r['heat']} | {r['comparison_intervals']} | {effect} | {ci} | {'可估计' if ok else '支撑不足'} |")
md+=['','零箱单列（不属于上表标准化曲线）：r_zhuan=0，15,034 条帖、11,012 个原帖；按该箱实际时间分布，观测均值与拟合均值均为 **1.770055**，拟合均值的原帖聚类95%区间 **[0.766304, 4.088578]**。']
(ROOT/'table_F2_review.md').write_text('\n'.join(md),encoding='utf8')

fig,axes=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
for ax,rows,title in [(axes[0],read(BASE/'reposts_vs_h_curve.csv'),'r_zhan: PPML unchanged'),(axes[1],positive,'r_zhuan: PPML + zero indicator; positive bins only')]:
 x=[int(r['heat_bin']) for r in rows]
 ax.plot(x,[float(r['adjusted_mean']) for r in rows],'.-',label='Full-sample time standardized prediction')
 ax.fill_between(x,[float(r['ci95_low']) for r in rows],[float(r['ci95_high']) for r in rows],alpha=.2,label='Original-post clustered 95% CI')
 ax.set(title=title,xlabel='Heat bin k (−1 = zero, where shown)',ylabel='Further reposts per repost')
 ax.grid(alpha=.2);ax.legend(fontsize=7)
fig.savefig(ROOT/'F2_review_standardized_curves.png',dpi=220)
fig.savefig(ROOT/'F2_review_standardized_curves.pdf')
plt.close(fig)
fig,ax=plt.subplots(figsize=(5.5,4),layout='constrained')
mean=float(zero['own_time_fitted_mean']);lo=float(zero['own_time_ci95_low']);hi=float(zero['own_time_ci95_high'])
ax.errorbar([0],[mean],yerr=[[mean-lo],[hi-mean]],fmt='o',capsize=5,label='Fitted mean; clustered 95% CI')
ax.scatter([.15],[float(zero['observed_mean'])],marker='x',label='Observed mean')
ax.set(xlim=(-.5,.7),xticks=[],ylabel='Further reposts per repost',title='r_zhuan = 0: actual zero-bin time distribution')
ax.legend(fontsize=8);ax.grid(axis='y',alpha=.2)
fig.savefig(ROOT/'r_zhuan_zero_own_time.png',dpi=220);plt.close(fig)

for label,folder in [('previous_ppml',BASE),('zero_indicator_ppml',NEW)]:
 dest=ROOT/'code'/label;dest.mkdir(parents=True,exist_ok=True)
 for filename in ['fit_ppml.py','model_basis.py','cluster_worker.py','finalize_clusters.py']:
  shutil.copy2(folder/filename,dest/filename)
for label,folder in [('previous_ppml',BASE),('zero_indicator_ppml',NEW)]:
 dest=ROOT/'model_comparisons'/label;dest.mkdir(parents=True,exist_ok=True)
 for path in folder.glob('reposts_vs_*'):
  if path.suffix in ('.csv','.json'):shutil.copy2(path,dest/path.name)
for filename in ['audit.py','finish.py','support.py','initial_audit.json','time_support.json','zero_comparison.csv']:
 shutil.copy2(AUDIT/filename,ROOT/'code'/filename)
(ROOT/'README_zh.md').write_text('''# F.2 待核对版本：r_zhuan 零箱指示变量 PPML

本版本仅导出结果，不修改论文或公开仓库，不覆盖旧结果。

主表见 table_F2_review.csv/.md。r_zhan 模型的315,992,251条样本、PPML估计和区间保持原样。r_zhuan 使用相同319,243,117条样本，模型为 log E[zhuan|X] = 截距 + 原热度自然样条(log1p(r_zhuan)) + I(r_zhuan=0) + 原转发延迟样条 + 原观察年龄样条。保留零结果，缺失不填零。正值热度样条与时间控制不变。模型已收敛。

## 两种预测口径严格分开

- r_zhuan_positive_standardized_curve.csv：仅正值箱。对完整h2分析样本的时间联合分布等权标准化，保留各帖自己的转发延迟与年龄，在各箱下边界设置热度，逐帖exp(Xβ)后平均；并非箱内实际热度平均。图 F2_review_standardized_curves 的右面板只画该正值标准化曲线，不接入零箱自身均值。
- r_zhuan_zero_own_time.csv：实际属于零箱的15,034条帖，用各自时间逐帖预测后等权平均，单独列报1.770055；观测均值也是同一批记录等权均值。单独图 r_zhuan_zero_own_time.png，不与标准化曲线连线。零箱指示变量在收敛时校准样本内零箱均值；该吻合不是独立验证。
- r_zhuan_zero_standardized_diagnostic_only.csv：新模型按全样本时间标准化的零预测，仅留作口径核验。其值约1.663910，与零箱自身1.770055不是同一估计对象。时间组合存在共同支撑不足，不能作为可靠的实际零箱均值解释，不纳入主曲线。

## 区间对比和推断

正值低至中段比较 k2–5 对 k10–13 更新为+1.488315，同时95%区间[1.420934,1.555695]。高段k14–17对k18–20仍支撑不足：原支持范围仅到k19，不补外推k20，不换区间。区段预测在log1p热度上各取300个等距点后平均，再取后段减前段。按原帖oid聚类sandwich方差与delta法；均值区间在log尺度构造保证非负，差值在原计数尺度构造；两比较同时区间沿用Bonferroni临界值2.2414027。标准化经验协变量分布视为固定。

table_F2_review.csv同时保留旧线性模型、原无零箱指示变量PPML和更新PPML的区段结果。model_comparisons中完整保留先前曲线和旧模型调整均值列；这些历史结果不是更新版本的主结果。对r_zhan不作新修改。r_zhuan正值区段推断基本不变，零箱解释需使用单列结果。

## 复算与共享

export_review.py为本次导出代码；code保留原PPML、新PPML及零箱复核代码。拟合脚本中的ROOT默认脚本所在目录，DATA及OLD为本机输入路径；复算需要按脚本中原路径连接私有Parquet，先运行fit_ppml.py，再运行cluster_worker/finalize_clusters。归档的导出代码默认读取本机原结果目录。压缩包仅含汇总表、图、说明、状态及代码，无逐帖ID、原始Parquet、拟合中间NPZ或聚类分片。
''',encoding='utf8')
with zipfile.ZipFile(ROOT/'F2_review_share.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in ROOT.rglob('*'):
  if p.is_file() and p.suffix in ('.py','.md','.csv','.json','.png','.pdf'):z.write(p,p.relative_to(ROOT))
with zipfile.ZipFile(ROOT/'F2_review_share.zip') as z:
 assert not any(p.endswith(('.npz','.parquet')) for p in z.namelist())
print('REVIEW EXPORT VERIFIED',ROOT)
