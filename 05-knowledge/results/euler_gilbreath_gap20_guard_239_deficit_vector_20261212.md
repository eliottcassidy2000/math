# Gap-20 guard deficits at 239

In the menu order of [the sharp-cap note](gauss_gilbreath_gap20_exact_guard_cap_241_20261212.md), the minimum numbers of uncovered half-offsets at prime cap 239 are **1, 0, 0, 1, 2, 1**. The deficits concern CRT guard covers, not actual prime occurrences. Reflection preserves them.

For menus 0, 3, and 5, the explicit cap-241 covers below charge 241 to a singleton of the unresolved set. Delete that guard to leave just one hole, respectively 435, 164, and 425. The sharp-cap note excludes zero holes; it also gives zero holes in menus 1 and 2. Menu 4 has a cap-239 cover leaving just 15 and 497, obtained by deleting 241 from its exhibited cover. Even allowing *any* one site to be erased does not suffice there.

Add an artificial row with all 84 possible singleton classes. At every split, pick or rule out one class. To certify a leaf, charge each row its maximum remaining captured weight. If the total is less than the demand, no cover survives that leaf. One run gives 10,829 nodes and 5,415 leaves, all checked by integer arithmetic, with minimum integer margin 2. Floating-point optimization only suggests splits and weights. The following Python program generates the tree, checks every leaf, saves it for independent replay, and checks the singleton witnesses.

```python
import json,numpy as np,sys
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
words=["572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839","572919291999875765732795697327516951695361596153697987996591635765732795:5976573279989978795:597875765736597215787536373839","572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899789756997875765736597215787536373839","572919291999875765732795697327516951695361596159637987996591635765732795:59765732799899787956997875765736597215787536373839","572919291999875765732795697327516951695361596159637987996591635765732795:5976573279989978795:597875765736597215787536373839","572919291999875765732795697327516951695361596159637987996591635765732795:59765732799899789756997875765736597215787536373839"]
W=[[[47,38],[59,39],[61,18],[67,51],[71,38],[73,13],[79,39],[83,10],[89,48],[97,34],[101,93],[103,102],[107,74],[109,106],[113,75],[127,49],[131,114],[137,27],[139,34],[149,32],[151,41],[157,59],[163,107],[167,55],[173,123],[179,2],[181,116],[191,47],[193,15],[197,8],[199,68],[211,142],[223,34],[227,89],[229,130],[233,4],[239,50],[241,194]],[[47,38],[59,16],[61,32],[67,39],[71,38],[73,13],[79,39],[83,18],[89,48],[97,82],[101,50],[103,51],[107,74],[109,75],[113,27],[127,49],[131,4],[137,69],[139,8],[149,96],[151,89],[157,68],[163,15],[167,55],[173,107],[179,84],[181,47],[191,123],[193,108],[197,133],[199,109],[211,101],[223,199],[227,43],[229,130],[233,64],[239,196],[241,164]],[[47,38],[59,16],[61,32],[67,39],[71,38],[73,13],[79,39],[83,18],[89,48],[97,82],[101,39],[103,41],[107,74],[109,75],[113,109],[127,8],[131,29],[137,86],[139,123],[149,96],[151,13],[157,68],[163,107],[167,145],[173,89],[179,84],[181,47],[191,175],[193,108],[197,133],[199,109],[211,142],[223,34],[227,15],[229,130],[233,64],[239,50],[241,184]]]
def offsets(w):
 y=[0]
 for a in w:y.append(y[-1]+(10 if a==':' else int(a)))
 return y
z={'S':[[2*x for x in offsets(w)] for w in words]};P=[p for p in range(3,240,2) if all(p%d for d in range(2,int(p**.5)+1))]
X=[x//2 for x in z['S'][4]]
legal={p:set(range(p))-{x%p for x in X} for p in P}
fixed={p:next(iter(s)) for p,s in legal.items() if len(s)==1}
U=[x for x in range(738) if x not in X and not any(x%p==r for p,r in fixed.items())]
spec='any'
for idx,H in zip((0,3,5),W):
 Y=offsets(words[idx]); P1=P+[241]
 legal1={p:set(range(p))-{a%p for a in Y} for p in P1}
 fixed1={p:next(iter(v)) for p,v in legal1.items() if len(v)==1}
 U1=[x for x in range(738) if x not in Y and not any(x%p==r for p,r in fixed1.items())]
 assert len({p for p,r in H})==len(H) and all(p not in fixed1 and r in legal1[p] for p,r in H)
 assert all(any(x%p==r for p,r in H) for x in U1)
 holes=[x for x in U1 if not any(x%p==r for p,r in H if p!=241)]
 assert holes==[{0:435,3:164,5:425}[idx]]
g={p:{x%p for x in U if x%p in s} for p,s in legal.items() if p not in fixed}
G=[(p,[(r,[i for i,x in enumerate(U) if x%p==r]) for r in sorted(s)]) for p,s in g.items() if s]
if spec=='any': G += [(0,[(x,[j]) for j,x in enumerate(U)])]
elif spec=='241': G += [(0,[(x,[j]) for j,x in enumerate(U) if all(a%241!=x%241 for a in X) and sum(a%241==x%241 for a in U)==1])]
n=84+len(G)
V=[(p,r,s,i) for i,(p,v) in enumerate(G) for r,s in v]
m=len(V); A=np.zeros((n,m))
for j,(p,r,s,i) in enumerate(V): A[s,j]=1;A[84+i,j]=-1
w=np.array([-1]*84+[1]*len(G))
arr=csc_matrix(A); groups=[[j for j,v in enumerate(V) if v[-1]==i] for i in range(len(G))]
Q=0;leaves=[]
def solve(g,depth=0):
 global Q
 Q+=1
 if Q%100==0: print(spec,Q,depth,flush=True)
 idx=[j for a in g for j in a]
 a=arr[:,idx]
 q=linprog(w,A_ub=a.T,b_ub=np.zeros(len(idx)),bounds=[(0,1)]*n,method='highs')
 if not q.success: raise Exception(q.message)
 if q.fun < -1e-8:
  for scale in [10000,1000000,100000000,10000000000]:
   b=[int(round(y*scale)) for y in q.x[:84]]
   if sum(b)>sum(max(sum(b[i] for i in V[j][2]) for j in a) for a in g):
    leaves.append(b)
    return len(leaves)-1
  raise Exception(q.fun)
 x=-q.ineqlin.marginals
 J=[(abs(v-.5),j) for v,j in zip(x,idx) if 1e-7<v<1-1e-7 and len(g[V[j][3]])>1]
 if not J:
  h=[(V[j][0],V[j][1]) for v,j in zip(x,idx) if v>.5]
  assert len({p for p,r in h})==len(h) and all(any((p and t%p==r) or (not p and t==r) for p,r in h) for t in U)
  print('FOUND',h,flush=True);sys.exit(0)
 j=min(J)[1];p,r,_,i=V[j];y=g.copy();z=g.copy();y[i]=[j];z[i]=[k for k in g[i] if k!=j]
 return [p,r,solve(y,depth+1),solve(z,depth+1)]
t=solve(groups)
print('DONE',spec,Q,len(leaves),flush=True)
json.dump(dict(tree=t,weights=leaves,U=U),open('g20_guard239_single_skip_certificate.json','w'))

```
