"""Run with python B05_matched.py B05_matched_input.csv.gz [B05_all_patient_pairs.csv].
Requires Python 3.10+, numpy, pandas and scipy >=1.11. Input from 21_export_pairs.R.
Row order of the input determines the Monte Carlo sample. No raw patient IDs are read from the gzip."""
from itertools import product
import sys, numpy as np, pandas as pd
from scipy.stats import rankdata, false_discovery_control, binomtest
rng=np.random.default_rng(123)
t1='SLC39A8 SLC39A14 SLC30A10 SLC11A2 ATP2C1 ATP13A1 TMEM165 TFRC'.split()
sets={'Full T1':t1,'T1 minus TFRC and SLC11A2':t1[:3]+t1[4:7],'Core Mn':t1[:3],'Core minus ZIP8':t1[1:3],'ZIP pair':t1[:2],**{k:[k] for k in t1[:3]}}
selected={'Full T1':'Full_T1','Core Mn':'Core_Mn','ZIP pair':'ZIP_pair','SLC39A8':'SLC39A8'}
def signed(x):
 x=x[x!=0]
 if not len(x):return 1.
 r=rankdata(abs(x))
 return np.mean(abs(np.array(list(product([-1,1],repeat=len(x))))@r)>=abs(np.sign(x)@r))
d=pd.read_csv(sys.argv[1],keep_default_na=False,na_values=[''])
check=pd.read_csv(sys.argv[2]) if len(sys.argv)>2 else None
rows=[];loo=[]
for cohort,n in [('Discovery',8),('Validation',6)]:
 a=d[d.cohort==cohort].set_index('gene')
 assert a.index.is_unique and set(a.bin)==set(range(1,21))
 x=a[[f'{r}_{i}' for r in ['OS','MY'] for i in range(1,n+1)]].to_numpy().reshape(len(a),2,n)
 assert np.isfinite(x).all()
 pools={b:np.flatnonzero(a.bin.to_numpy()==b) for b in range(1,21)}
 for group,genes in sets.items():
  ix=a.index.get_indexer(genes)
  assert min(ix)>=0
  diff=x[ix].mean(0);obs=np.median(diff,axis=1)
  pool=[pools[a.bin.iloc[k]] for k in ix]
  # The original matching scheme allows all genes, including the index gene.
  if len(ix)==1:
   null=np.median(x[pool[0]],axis=2)
  elif len(ix)==2:
   null=np.concatenate([np.median((x[left,None,:,:]+x[pool[1]][None,:,:,:])/2,axis=3).reshape(-1,2) for left in np.array_split(pool[0],32)])
  else:
   sampled=np.column_stack([rng.choice(h,size=100000,replace=True) for h in pool])
   null=np.concatenate([np.median(x[q].mean(1),axis=2) for q in np.array_split(sampled,10)])
  exact=len(ix)<=2
  for j,ref in enumerate(['OS_Osteoblastic','Myeloid']):
   v=diff[j]
   if check is not None and group in selected:
    sub=check[(check.Cohort==cohort)&(check.Reference==ref)&(check.Gene_set==selected[group])]
    np.testing.assert_allclose(v,sub.Difference,atol=1e-10)
   if group=='Full T1' and cohort=='Discovery' and j==0:assert round(obs[j],3)==.649
   ge=int(sum(null[:,j]>=obs[j]-1e-12))
   p=ge/len(null) if exact else (ge+1)/(len(null)+1)
   rows.append([cohort,ref,group,n,sum(v>0),sum(v==0),obs[j],signed(v),np.median(null[:,j]),'Exact' if exact else 'Sampled',len(null),ge,p])
   if group=='Full T1':
    for k,g in enumerate(genes):
     delta=np.delete(x[ix,j,:],k,axis=0).mean(0)
     loo.append([cohort,ref,g,n,sum(delta>0),np.median(delta),signed(delta)])
r=pd.DataFrame(rows,columns='Cohort Reference Set N Higher Tied Median Wilcoxon_P Null_median Method N_null GE Matched_P'.split())
r['Matched_BH']=false_discovery_control(r.Matched_P)
r['Wilcoxon_BH']=false_discovery_control(r.Wilcoxon_P)
l=pd.DataFrame(loo,columns='Cohort Reference Omitted N Higher Median Wilcoxon_P'.split())
l['BH_within_8']=l.groupby(['Cohort','Reference']).Wilcoxon_P.transform(lambda y:false_discovery_control(y))
po=[]
for g in selected:
 for ref in ['OS_Osteoblastic','Myeloid']:
  a=r[(r.Set==g)&(r.Reference==ref)]
  n=int(a.N.sum()-a.Tied.sum());k=int(a.Higher.sum())
  po.append([ref,g,n,k,binomtest(k,n).pvalue])
s=pd.DataFrame(po,columns='Reference Set N Higher Sign_P'.split())
s['BH_within_8']=false_discovery_control(s.Sign_P)
for f,t in [('matched',r),('omit',l),('pooled',s)]:t.to_csv(f+'.csv',index=False)
print(r[['Cohort','Reference','Set','Higher','Median','GE','Matched_P','Matched_BH']].round(6).to_string(index=False))
