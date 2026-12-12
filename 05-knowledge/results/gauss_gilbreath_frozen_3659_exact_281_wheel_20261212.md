# The frozen 3659 word also needs prime 281

[Euclid](euclid_gilbreath_frozen_wheel_weighted_overlap_271_277_20261212.md) showed 281 is the family cutoff for the 18 frozen depth-163 words, by excluding wheel cutoff 277 for the word with right wing 3299; he supplied 277-wheels for 16 other words and left the 3659 word undecided. The **3659 word likewise has minimum cutoff 281**, in both orientations. Consequently **exactly two of the 18 need 281**, and exactly 16 admit a wheel through 277. This does not decide minima within the 16.

The upper certificate is [Riemann's 281 wheel](riemann_gilbreath_frozen_wheels_cutoff_281_20261212.md), translated to the first mark as origin and replayed on all sites. For the lower certificate I applied Euclid's capacity-tree method to the remaining word. Its exact integer replay validates **18,382 reachable states: 10,443 strict dual leaves and 7,939 split states**. There is no assumption that old phases remain fixed, except where a prime has only one legal phase. Reflection preserves optimal cutoff. This concerns wheel construction, not whether the word occurs at prime starts.

## Replay

1. Save the first block as `prep.py`, generate the actual gap menus and verify the upper wheel.
2. Save the second as `solver.py`, run `python solver.py 3 277` (SciPy required). It generates a local certificate file `gil-lp-tree-3-277.json`. The floating solver only proposes weights, not decisions trusted by verification.
3. Save the third as `verify.py`, run `python verify.py gil-wheel-data.json gil-lp-tree-3-277.json`. The verifier uses integer arithmetic and the Python standard library. It rederives allowed branches, rechecks each strict capacity deficit, and rejects any purported proof that allows all gaps to be covered along a branch. Node counts may depend on the LP implementation; the observed verifier output was `VERIFIED 18382`.

When two phases of one prime have the same remaining hits, keep one. Removing a phase contained in another phase of the same prime is harmless. At any branch, remaining gap weight minus the sum of maximal phase weights measures the certificate's deficit. A negative deficit means available slack; any choice losing more than that slack cannot participate. Branch on every surviving option for the selected gap. These are the same search reductions as in Euclid's 3299 case, applied independently to the full literal 3659 menus.

```python
import json
W="91999899723756799659967356337695169516359675949516959675345754573659961596375631569316329937327653153673989334951875121299759498733572751875721354579239349578793659"
P=[[3,2],[5,1],[7,1],[11,2],[13,3],[17,1],[19,2],[23,4],[29,27],[31,2],[37,34],[41,32],[43,22],[47,13],[53,8],[59,48],[61,29],[67,48],[71,27],[73,32],[79,40],[83,58],[89,84],[97,5],[101,11],[103,30],[107,35],[109,41],[113,88],[127,67],[131,80],[137,84],[139,16],[149,132],[151,33],[157,143],[163,18],[167,50],[173,151],[179,12],[181,143],[191,21],[193,130],[197,7],[199,117],[211,175],[223,24],[227,128],[229,39],[233,49],[239,25],[241,210],[251,141],[257,139],[263,149],[269,144],[271,51],[277,195],[281,4]]
M=[0]
for c in W: M.append(M[-1]+int(c))
assert len(W)==164
z=list(map(int,W))
while len(z)>1:z=[abs(x-y) for x,y in zip(z,z[1:])]
assert z==[6]
S=set(M); U=set(range(M[-1]+1))-S
assert all(not any(x%p==r for p,r in P) for x in S)
assert all(any(x%p==r for p,r in P) for x in U)
G={}
for p,_ in P:
 if p>277:break
 used={x%p for x in M}
 G[p]={r:{x for x in U if x%p==r} for r in range(p) if r not in used}
assert all(G.values())
F=set().union(*(next(iter(opt.values())) for opt in G.values() if len(opt)==1))
V=U-F
options=[{'p':p,'opts':[(r,sorted(a&V)) for r,a in opt.items() if a&V]}
         for p,opt in G.items() if len(opt)>1]
json.dump({'3':{'left':sorted(V),'options':[o for o in options if o['opts']]}},open('gil-wheel-data.json','w'))

```

```python
import json,numpy as np,sys
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import time
k,cap=map(int,sys.argv[1:3]);data=json.load(open('gil-wheel-data.json'))[str(k)]
U=data['left']; L=len(U); iU={x:i for i,x in enumerate(U)}
G=[(z['p'],[(r,sum(1<<iU[x] for x in S)) for r,S in z['opts'] if S]) for z in data['options'] if z['p']<=cap]
def bits(t):
 while t:
  b=t&-t;yield b.bit_length()-1;t^=b
nodes=0; store={}; last=time.time()
def DFS(u,g):
 global nodes,last
 if not u:return ('yes',[])
 z=u,g
 if z in store:return ('mem',None)
 nodes+=1
 if nodes%500==0: print(nodes,len(store),time.time()-last,flush=True)
 rem=list(bits(u)); idx={j:i for i,j in enumerate(rem)}; gg=[]
 inv={s:[] for s in rem}
 for p in bits(g):
  P={a&u:r for r,a in G[p][1] if a&u}
  O=[(r,a,list(bits(a))) for a,r in P.items() if not any(a!=b and (a|b)==b for b in P)]
  if O:gg.append((p,O))
 for j,(p,O) in enumerate(gg):
  for l,(r,b,S) in enumerate(O):
   for s in S:inv[s].append((j,l))
 for s,V in inv.items():
  if not V:store[z]=('zero',s);return ('no',None)
 s=min(inv,key=lambda x:len(inv[x]))
 if len(inv[s])>1:
  a=[];cs=[];v=[]; col=0;W=len(gg)
  for p,O in gg:
   for r,b,S in O:
    a.append(p);cs.append(col);v.append(1.)
    for s0 in S:a.append(W+idx[s0]);cs.append(col);v.append(-1.)
    col+=1
  gmap={p:j for j,(p,O) in enumerate(gg)}
  # Convert prime IDs in the first row of each option into compressed group rows.
  a=[gmap[t] if x==1 else t for t,x in zip(a,v)]
  for j in range(len(rem)):a.append(W+j);cs.append(col);v.append(1.)
  M=csc_matrix((v,(a,cs)),shape=(W+len(rem),col+1));obj=np.zeros(col+1);obj[-1]=-1
  ans=linprog(obj,A_ub=M,b_ub=[1]*W+[0]*len(rem),bounds=(0,None),method='highs')
  w={x:max(0,round(-c*1e8)) for x,c in zip(rem,ans.ineqlin.marginals[W:])}
  goal=sum(w.values()); mx=[max(sum(w[x] for x in S) for r,b,S in O) for p,O in gg]; sl=sum(mx)-goal
  if sl<0:store[z]=('dual',[w[s] for s in rem]);return ('no',None)
  allowed=[[sum(w[x] for x in S)>=mx[j]-sl for r,b,S in O] for j,(p,O) in enumerate(gg)]
  sor={s:[(j,l) for j,l in I if allowed[j][l]] for s,I in inv.items()}
  s=min(sor,key=lambda x:len(sor[x]))
  V=sor[s]
 else:
  w=None;V=inv[s]
 mask=[]
 for j,l in V:
  p,O=gg[j];r,b,S=O[l]
  status,res=DFS(u&~b,g&~(1<<p))
  if status=='yes':return status,[(G[p][0],r)]+res
  mask.append([p,r])
 store[z]=('split',s,None if w is None else [w[t] for t in rem],mask)
 return ('no',None)
r=DFS((1<<L)-1,(1<<len(G))-1); print(r,nodes,len(store),flush=True)
json.dump([[str(u),str(g),q] for (u,g),q in store.items()],open(f'gil-lp-tree-{k}-{cap}.json','w'))
```

```python
# Solver-independent verifier for the 3659 certificate.

import json,sys
d=json.load(open(sys.argv[1]))['3']
rows=json.load(open(sys.argv[2]))
T={(int(u),int(g)):a for u,g,a in rows}
assert len(T)==len(rows)
L=d['left']; ids={x:i for i,x in enumerate(L)}
def bits(mask):
 while mask:
  lo=mask&-mask;yield lo.bit_length()-1;mask^=lo
G=[[(r,sum(1<<ids[x] for x in S)) for r,S in a['opts'] if S] for a in d['options'] if a['p']<=277]
seen=set()
def check(u,g):
 assert u
 if (u,g) in seen:return
 a=T[u,g]
 V={}
 for p in bits(g):
  modes={S&u:r for r,S in G[p] if S&u}
  V[p]={r:S for S,r in modes.items() if not any(S!=W and (S|W)==W for W in modes)}
 if a[0]=='zero':
  b=1<<a[1];assert b&u and all(not b&S for modes in V.values() for S in modes.values())
 else:
  S0=list(bits(u))
  W=a[1] if a[0]=='dual' else a[2]
  if W is not None:
   assert len(W)==len(S0) and all(isinstance(w,int) and w>=0 for w in W)
   wt=dict(zip(S0,W)); z=lambda X:sum(wt[i] for i in bits(X))
   mx={p:max(map(z,m.values()),default=0) for p,m in V.items()}
   budget=sum(mx.values())-sum(W)
  if a[0]=='dual':
   assert budget<0
  else:
   assert a[0]=='split'
   j=a[1]; b=1<<j;assert b&u
   D={(p,r) for p,m in V.items() for r,S in m.items() if b&S and (W is None or mx[p]-z(S)<=budget)}
   assert D==set(map(tuple,a[3]))
   for p,r in D:
    check(u&~V[p][r],g&~(1<<p))
 seen.add((u,g))
check((1<<len(L))-1,(1<<len(G))-1)
assert len(seen)==len(T)
print("VERIFIED",len(seen))
```
