import itertools,collections,math

import sympy as sp
from fractions import Fraction as F
def topology(B):
 iset=sorted({p//2 for p in B})
 states=list(itertools.product(range(2),repeat=2+len(iset)+len(B)));index={s:i for i,s in enumerate(states)}
 starts=[i for i,x in enumerate(states) if not any(x[1:])]
 adj=[];N=len(states)
 for x in states:
  c,d=x[:2];e=dict(zip(iset,x[2:2+len(iset)]));f=dict(zip(B,x[2+len(iset):]));z=collections.Counter()
  for u in (0,1):
   for b in range((c^u)+1):
    v=d^(b|c);ee=[e[i]^(c|(d^i)) for i in iset];ff=[f[p]^((d^(p//2))|(e[p//2]^(p%2))) for p in B]
    y=(u,v,*ee,*ff);z[index[y]]+=2**b
  assert sum(z.values())==4;adj.append(z)
 return states,starts,adj
def components(adj):
 n=len(adj);seen=set();order=[];rev=[[] for _ in adj]
 for i,z in enumerate(adj):
  for j in z:rev[j].append(i)
 def dfs(v):
  if v in seen:return
  seen.add(v)
  for x in adj[v]:dfs(x)
  order.append(v)
 for i in range(n):dfs(i)
 seen=set();out=[]
 def back(v,c):
  if v in seen:return
  seen.add(v);c.add(v)
  for x in rev[v]:back(x,c)
 for i in reversed(order):
  if i not in seen:
   c=set();back(i,c);out.append(c)
 return out
def period(adj,C):
 root=next(iter(C));lev={root:0};queue=[root];g=0
 for i in queue:
  for j in adj[i]:
   if j not in C:continue
   if j not in lev:lev[j]=lev[i]+1;queue.append(j)
   else:g=math.gcd(g,lev[i]+1-lev[j])
 assert len(lev)==len(C)
 return abs(g),lev

Pvals=set(range(1,12))|{16,32,64,128,256};counts=collections.defaultdict(F)
for mask in range(1,16):
 B=[p for p in range(4) if mask>>p&1];states,starts,adj=topology(B);N=len(states);iset=sorted({p//2 for p in B})
 for choice in itertools.product(range(4),repeat=len(B)):
  weight=F((-1)**(len(B)+1)*math.prod([3,1,1,-1][j] for j in choice),4**len(B));sig=[]
  for x in states:
   c,d=x[:2];e=dict(zip(iset,x[2:2+len(iset)]));f=dict(zip(B,x[2+len(iset):]));z=0
   for p,a in zip(B,choice):
    for j in (0,1):
     if a>>j&1:z^=(e[p//2]^(p%2))|(f[p]^j)
   sig.append((-1)**z)
  for start in starts:
   v=[0]*N;v[start]=1
   for P in range(1,max(Pvals)+1):
    w=[0]*N
    for i,z in enumerate(v):
     if z:
      z*=sig[i]
      for j,k in adj[i].items():w[j]+=z*k
    v=w
    if P in Pvals:counts[P]+=weight*v[start]
 print('done mask',mask,flush=True)
for P in sorted(Pvals):
 n=counts[P];assert n.denominator==1;q=n/(4**P+(-2)**P);print(P,n,float(q),flush=True)
