import sys,json,csv,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'sensitivity'))
import fit_ppml as f
import numpy as np
old=Path('D:/weibo_april_filtered/f2_ppml_2026-12-17')
v=json.loads((ROOT/'initial_audit.json').read_text())
zero=np.load(ROOT/'zero_internal.npz')
sp=f.model(19)
b=np.load(ROOT/'sensitivity/reposts_vs_h2_solution.npz')['beta']
X=f.design(sp,np.zeros(v['n'],dtype=np.int64),zero['delay'],zero['age'])
newmean=float(np.exp(X@b).mean())
def own_ci(folder,design,beta):
 inv=np.load(folder/'reposts_vs_h2_solution.npz')['information_inverse']
 meat=np.zeros_like(inv);g=0
 for part in (folder/'cluster_parts/h2').glob('*.npz'):
  a=np.load(part);meat+=a['meat'];g+=int(a['clusters'])
 n=319243117;p=len(beta)
 cov=inv@meat@inv*g/(g-1)*(n-1)/(n-p)
 mu=np.exp(design@beta);grad=design.T@mu/len(mu);mean=mu.mean()
 se=np.sqrt(max(0,grad@cov@grad));return mean*np.exp(np.array([-1,1])*f.Z*se/mean)
new_ci=own_ci(ROOT/'sensitivity',X,b)
ob=np.load(old/'reposts_vs_h2_solution.npz')['beta']
ox=X[:,:-1];old_ci=own_ci(old,ox,ob)
rows=[dict(model='original PPML',population='actual zero-bin records; equal record weights',n=v['n'],observed_mean=v['observed_mean'],fitted_mean=v['own_fitted_mean']),dict(model='original PPML',population='full model time standardization; equal record weights',n=319243117,observed_mean='',fitted_mean=v['standardized_mean']),dict(model='PPML plus zero indicator',population='actual zero-bin records; equal record weights',n=v['n'],observed_mean=v['observed_mean'],fitted_mean=newmean)]
for row,ci in zip(rows,[old_ci,[0.00034959106143993556,0.06358765253060548],new_ci]):row.update(ci95_low=float(ci[0]),ci95_high=float(ci[1]))
with (ROOT/'zero_comparison.csv').open('w',encoding='utf-8-sig',newline='') as out:
 w=csv.DictWriter(out,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with (ROOT/'preset_effects_comparison.csv').open('w',encoding='utf-8-sig',newline='') as out:
 allrows=[]
 for label,path in [('original',old),('zero_indicator',ROOT/'sensitivity')]:
  for r in f.read(path/'reposts_vs_h2_effects.csv'):allrows.append(dict(model=label,**r))
 w=csv.DictWriter(out,fieldnames=allrows[0]);w.writeheader();w.writerows(allrows)
assert abs(newmean-v['observed_mean'])<1e-4
print('OWN ZERO MEAN',newmean,flush=True)
sens=f.read(ROOT/'sensitivity/reposts_vs_h2_effects.csv')[0]
orig=f.read(old/'reposts_vs_h2_effects.csv')[0]
report=f'''# 零箱最终复核

| 模型与预测总体 | 等权观测均值 | 拟合均值 |
|---|---:|---:|
| 原 PPML；15,034 条零箱记录自身时间 | {v['observed_mean']:.6f} | {v['own_fitted_mean']:.6f} |
| 原 PPML；319,243,117 条记录全样本时间标准化 | 不适用 | {v['standardized_mean']:.6f} |
| 加零箱指示变量；同一批零箱记录自身时间 | {v['observed_mean']:.6f} | {newmean:.6f} |

零箱自身时间分布下拟合均值的原帖聚类95%区间：原 PPML [{old_ci[0]:.6f}, {old_ci[1]:.6f}]；零箱指示变量模型 [{new_ci[0]:.6f}, {new_ci[1]:.6f}]。

预设上升区段 k2–5 对 k10–13：原模型差值 {orig['difference']}，95% CI [{orig['ci95_low']}, {orig['ci95_high']}]；敏感性模型 {sens['difference']}，95% CI [{sens['ci95_low']}, {sens['ci95_high']}]；敏感性同时95% CI [{sens['simultaneous95_low']}, {sens['simultaneous95_high']}]。高区段比较仍因 k20 不在可解释范围内而不可可靠估计。

主要差距来自原连续样条的零箱局部拟合偏差，非标准化口径。原 PPML 可保留作为原设定对照，但其零箱预测不适合作为零箱收益水平的可靠估计；完整结果应同时报告本敏感性。全样本标准化零预测还包含未得到零箱时间组合覆盖的位置，不能当作可靠的零箱均值解释。零箱指示变量使零箱总残差在收敛时为零，因此样本内零箱均值校准本身不是独立的模型验证。置信区间与变化见汇总 CSV，未修改论文及公开仓库。
'''
(ROOT/'conclusion_zh.md').write_text(report,encoding='utf8')
with zipfile.ZipFile(ROOT/'F2_zero_bin_audit_share.zip','w',zipfile.ZIP_DEFLATED) as out:
 for path in ROOT.rglob('*'):
  if path.is_file() and path.suffix in ('.py','.md','.csv','.json') and '__pycache__' not in str(path):out.write(path,path.relative_to(ROOT))
print(report,flush=True)
