# Eight planes: the standard even normal chart cannot use a cubic multiplier

For the [open eight-plane q=1 target](https://hodge.computer/#case/eight-plane-configuration), there is no certificate denominator
    D = F_X0 S + F T
with S a nonzero homogeneous cubic of definite Y-parity and T an arbitrary homogeneous quadratic, even over C. In particular the natural involution-even normal-chart denominator D=F_X0 S cannot have degree eight. This advances the fixed chart over the [degree-seven coordinate-polar obstruction](https://github.com/eliottcassidy2000/math/blob/15b4971e062d2e36dc6b3bc0f0dace4f2dcf580e/research/heraclitus_hodge_eight_plane_degree_seven_coordinate_polar_obstruction_20261215.md), not the general degree bound or the normal chart with a mixed-parity cubic.

As in the [pure-block polar proof](https://github.com/eliottcassidy2000/math/blob/610245e3b1a233df084ff08bd5bfa559c27f7f06/research/hodge-eight-plane-degree-seven-pure-block-polar-obstruction.md), the Euler gauge removes F T. Normalized E1 and the Koszul relations give N ≡ A S e_X0 modulo J, and the normalized E2 implies A F_X0X0 S²∈J. It suffices to test this necessary condition. Because S has definite parity, its square is Y-even.

## The exact obstruction

Over F_101 build the odd degree-16 partial-multiple matrix from the [pinned 236-term sextic](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec). Its Jacobian part has rank 9,684, its characteristic-zero Koszul dimension. Appending A F_X0X0 times the 236 even degree-six monomials gives rank 9,902, leaving an 18-dimensional kernel on the degree-six slots. The quotient by the Jacobian part is free at 101 since that rank equals its rational dimension.

In each parity, S has 28 coefficient slots. Pull back the 218 quotient conditions along S↦S². The resulting homogeneous quadratic equations span 199 independent forms in the coefficient slots. Their linear multiples span a 3,676-dimensional cubic space. Importantly, this space contains 27 distinct *individual coefficient cubes*, not just a space of a known rank. They force those 27 coefficients to vanish over the algebraic closure. In even parity only the coefficient of X0 X1 X2 could still be nonzero; in odd parity only the coefficient of Y0 Y1 Y2 could. The square of each of those monomials fails the original quotient condition. Thus no nonzero cubic of either parity survives.

Any characteristic-zero solution would give an algebraic point on the projective square-kernel equations and, after dividing by a suitable scalar at a place above 101, a nonzero reduction of the same parity. Jacobian saturation at 101 preserves the necessary condition, so the finite exclusion is exact over C. This does not assert that all degree-eight denominators have polar form.

## Replay

Use python-flint 0.9.0 and the pinned instance record:
    python verify.py instance.rec 0
    python verify.py instance.rec 1
The two parity runs may take a few minutes.

```python
from flint import nmod_mat
import re,sys,time
p=101
direction=0
s=3
D=2*s+10
def mon(d,n=6):
 if n==1:
  yield (d,); return
 for a in range(d+1):
  for t in mon(d-a,n-1):yield (a,)+t
def par(t):return sum(t[3:])%2
def key(t):return sum(a<<(5*i) for i,a in enumerate(t))
def deriv(F,i):
 return [(tuple(a-(j==i) for j,a in enumerate(t)),c*t[i]%p) for t,c in F if t[i] and c*t[i]%p]
raw=open(sys.argv[1]).read().split('\nF:')[1].split('\nA:')[0]
F=[]
for x in re.sub(r'\s+','',raw).split('+'):
 m,d=(x.split('/')+['1'])[:2]
 mc=re.match(r'\d+',m)
 c=int(mc.group(0)) if mc else 1
 aa=[0]*6
 for v,i,e in re.findall(r'([XY])([0-2])(?:\*\*(\d+))?',m):aa[int(i)+3*(v=='Y')]=int(e or 1)
 F.append((tuple(aa),c*pow(int(d),-1,p)%p))
assert len(F)==236
G=[deriv(F,i) for i in range(6)]
H=deriv(G[direction],direction)
rows={key(t):i for i,t in enumerate(t for t in mon(D) if par(t)==1)}
columns=[(key(t),[(key(u),v) for u,v in g]) for i,g in enumerate(G) for t in mon(D-5) if par(t)^(i>=3)==1]
C=len(columns)
C2=sum(1 for i in range(6) for j in range(i+1,6) for t in mon(D-10) if par(t)^(i>=3)^(j>=3)==1)
C3=sum(1 for i in range(6) for j in range(i+1,6) for k in range(j+1,6) for t in mon(D-15) if par(t)^(i>=3)^(j>=3)^(k>=3)==1) if D>=15 else 0
A=(3,0,0,3,0,0)
columns += [(key(t)+key(A),[(key(u),v) for u,v in H]) for t in mon(2*s) if par(t)==0]
M=nmod_mat(len(rows),len(columns),p)
for j,(t,P) in enumerate(columns):
 for u,c in P:M[rows[t+u],j]=c
print('prime',p,'dir',direction,'size',len(rows),len(columns),'J expected',C-C2+C3,'target',len(columns)-C,flush=True)
import json
from itertools import permutations
R,r=M.rref()
piv=[]
for i in range(r):
 j=(piv[-1]+1 if piv else 0)
 while not R[i,j]: j+=1
 piv.append(j)
J={j:i for i,j in enumerate(piv) if j>=C}
fre=sorted(set(range(C,len(columns)))-set(piv)); b=len(fre); coord=[]
for j in range(C,len(columns)):
 if j in fre: coord.append([int(x==j) for x in fre])
 else: coord.append([(-int(R[J[j],x]))%p for x in fre])
mons=[t for t in mon(2*s) if par(t)==0]

import sys,json,itertools,time
from flint import nmod_mat
p=101
parity=int(sys.argv[2])
mons=[t for t in mon(6) if par(t)==0]; K=coord
assert b==18 and r-len(qr)==9684
mons=[tuple(u) for u in mons]
idx={t:i for i,t in enumerate(mons)}
z=nmod_mat(K,p).transpose()
R,r=z.rref()
piv=[]
for i in range(r):
 j=(piv[-1]+1 if piv else 0)
 while not R[i,j]:j+=1
 piv.append(j)
def seq(d,n=6):
 if n==1:yield(d,);return
 for a in range(d+1):
  for t in seq(d-a,n-1):yield(a,)+t
S=[t for t in seq(3) if sum(t[3:])%2==parity]; m=len(S)
pairs=list(itertools.combinations_with_replacement(range(m),2))
pos=[idx[tuple(x+y for x,y in zip(S[a],S[b]))] for a,b in pairs]
A=[]
for j in sorted(set(range(len(mons)))-set(piv)):
 c=[0]*len(mons); c[j]=1
 for v,k in enumerate(piv): c[k]=-int(R[v,j])%p
 A.append([c[s]*(1 if a==b else 2)%p for (a,b),s in zip(pairs,pos)])
Q,d=nmod_mat(A,p).rref()
Q=[[int(Q[i,j]) for j in range(len(pairs))] for i in range(d)]
print('parity',parity,'variables',m,'rank quadrics',d,flush=True)
tri=list(itertools.combinations_with_replacement(range(m),3))
ti={t:i for i,t in enumerate(tri)}
T=nmod_mat(d*m,len(tri),p)
for i,row in enumerate(Q):
 for j,c in enumerate(row):
  if c:
   a,b=pairs[j]
   for k in range(m):T[i*m+k,ti[tuple(sorted((a,b,k)))]]=c
R,r=T.rref()
piv=[]; unit=[]
for i in range(r):
 j=(piv[-1]+1 if piv else 0)
 while not R[i,j]:j+=1
 piv.append(j)
 if tri[j][0]==tri[j][2] and not any(R[i,k] for k in range(j+1,len(tri))):unit.append(tri[j][0])
missing=set(range(m))-set(unit)
assert len(missing)==1 and r==3676 and d==199
only=missing.pop()
assert A and any(row[pairs.index((only,only))] for row in A)
print('cubic rank',r,'only remaining monomial',S[only],'; its square is rejected',flush=True)
```
