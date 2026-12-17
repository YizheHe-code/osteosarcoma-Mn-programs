import numpy as np,pandas as pd
a=pd.read_csv('upload/B05_matched_input.csv.gz',keep_default_na=False,na_values=['']).query("cohort=='Discovery'").set_index('gene')
seed=123
for _ in range(51):seed=(69069*seed+1)%2**32
st=[]
for _ in range(624):
 seed=(69069*seed+1)%2**32;st.append(seed)
rs=np.random.RandomState()
rs.set_state(('MT19937',np.array(st,dtype='uint32'),624,0,0.))
u=rs.randint(0,2**32,size=40000,dtype='uint32')/2**32
print(u[:5])
it=iter(u)
def draw(n):
 m=2**(n-1).bit_length()
 while True:
  k=int(next(it)*65536)%m
  if k<n:return k
t='SLC39A8 SLC39A14 SLC30A10 SLC11A2 ATP2C1 ATP13A1 TMEM165 TFRC'.split()
pools=[np.where(a.bin==a.bin.loc[g])[0] for g in t]
ids=np.array([[p[draw(len(p))] for p in pools] for _ in range(1000)])
z=a.filter(regex='^OS_')
o=np.median(z.loc[t].mean())
n=np.median(z.values[ids].mean(1),axis=1)
print(o,np.median(n),sum(n>=o),max(n))
