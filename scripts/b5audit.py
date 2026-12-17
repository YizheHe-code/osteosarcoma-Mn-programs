import pandas as pd,numpy as np
from scipy.stats import wilcoxon,binomtest,false_discovery_control
d=pd.read_csv('upload/B05_all_patient_pairs.csv')
assert len(d)==112 and np.allclose(d.Score_OC-d.Score_Ref,d.Difference,atol=1e-12)
assert d.groupby(['patient','Gene_set']).Score_OC.nunique().max()==1
w=d.pivot(index=['Cohort','patient','Reference'],columns='Gene_set',values='Difference')
assert w.notna().all().all() and len(w)==28
w['SLC39A14']=2*w.ZIP_pair-w.SLC39A8
w['SLC30A10']=3*w.Core_Mn-2*w.ZIP_pair
w[np.abs(w)<1e-10]=0
g=['Full_T1','Core_Mn','ZIP_pair','SLC39A8']
t=[]
for (ref,),a in w.groupby(['Reference']):
 for k in g:
  u=a[k]
  row=[ref,k]
  for c in ['Discovery','Validation']:
   x=u.loc[c];assert len(x)==(8 if c=='Discovery' else 6)
   row+=[sum(x>0),np.median(x),wilcoxon(x,method='exact').pvalue]
  row += [sum(u>0),binomtest(sum(u>0),len(u)).pvalue]
  t.append(row)
s=pd.DataFrame(t,columns='ref set Dpos Dmed Dp Vpos Vmed Vp Pos P'.split())
s['BH']=false_discovery_control(s.P)
print(s.round(7).to_string(index=False))
print(w.groupby('Reference').min().round(4).to_string())
print(w.groupby('Reference').apply(lambda x:(x>0).sum()).to_string())
print(w.loc[w.ZIP_pair<=.15].round(4))
print(w.max())
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':9})
fig=plt.figure(figsize=(8,7.2))
fig.text(.025,.954,'Fig. S5   Patient-level differences in osteoclast expression scores',size=12.4,weight='bold',color='#142d41')
fig.text(.025,.918,'Each cell shows the osteoclast score minus the reference score in the same patient.',color='#3a5565')
cmap=LinearSegmentedColormap.from_list('div',['#ac3e19','#f5bc95','#fffaf6','#ffffff','#eff7f7','#7bc8be','#126c70','#083c50'],N=1024)
norm=TwoSlopeNorm(0,-1.25,4.75)
cmap=LinearSegmentedColormap.from_list('div',[(0,'#ae431e'),(.47,'#fce1cd'),(.5,'#fff'),(.55,'#caf0e9'),(.685,'#4aa99f'),(1,'#073d55')],N=1024)
ids=[p for c in ['Discovery','Validation'] for p in sorted(d.loc[d.Cohort==c,'patient'].unique(),key=lambda x:int(''.join(filter(str.isdigit,x))))]
for ix,(ref,h) in enumerate([('OS_Osteoblastic','A   Osteoblastic OS reference'),('Myeloid','B   Myeloid reference')]):
 x0=.114+ix*.447
 ax=fig.add_axes([x0,.286,.409,.53])
 a=w.xs(ref,level=2).droplevel(0).loc[ids,g].values
 im=ax.imshow(a,cmap=cmap,norm=norm,aspect='auto')
 ax.set_xticks(range(4),['Full T1','Core Mn','ZIP pair','SLC39A8'])
 ax.xaxis.tick_top();ax.tick_params(length=0,pad=5,labelsize=8.5)
 ax.set_yticks(range(14),ids if ix==0 else ['']*14)
 for spine in ax.spines.values():spine.set_visible(False)
 for j in range(14):
  for k in range(4):
   v=a[j,k];ax.text(k,j,(f'{v:.4f}' if -0.005<v<0 else f'{v:.2f}').replace('-','−'),ha='center',va='center',color='white' if v>2.1 or v<-.84 else '#0b2637',fontsize=8.4)
 for k in range(4):ax.text(k,14.25,f'{sum(a[:,k]>0)}/14',ha='center',va='center',weight='bold',fontsize=8.5)
 ax.axhline(7.5,color='#21394d',lw=1.2)
 fig.text(x0,.86,h,weight='bold',size=10.2,color='#173d53')
fig.text(.019,.665,'Discovery',rotation=90,va='center',weight='bold',fontsize=8.5)
fig.text(.019,.40,'Validation',rotation=90,va='center',weight='bold',fontsize=8.5)
fig.text(.103,.257,'Positive',ha='right',va='center',weight='bold',size=8.2)
cb=fig.colorbar(im,cax=fig.add_axes([.31,.20,.45,.015]),orientation='horizontal',ticks=[-1,-.5,0,1,2,3,4])
cb.outline.set_visible(False);cb.ax.tick_params(length=2,labelsize=8)
fig.text(.025,.203,'Paired difference (z-score units)',size=8.6)
for j,l in enumerate(['Full T1 includes eight genes. Core Mn includes SLC39A8, SLC39A14 and SLC30A10. The ZIP pair includes','SLC39A8 and SLC39A14. The last column shows SLC39A8 alone. Scores average gene expression z-scores','calculated within each cohort. Each comparison requires at least 20 cells of each type per patient.','Positive counts use unrounded differences. Gene sets overlap and were compared in exploratory analyses.']):
 fig.text(.025,.124-j*.026,l,fontsize=8.5,color='#283f52')
plt.savefig('Figure_S5_B05.pdf')
