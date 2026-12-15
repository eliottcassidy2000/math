# Eight planes: no degree-seven quadratic multiple of a pure-block polar

The [eight-plane target, instance 81](https://hodge.computer/#case/eight-plane-configuration), is open. We rule out one family including infinitely many non-coordinate polar directions. For the fixed sextic F and A=X0^3 Y0^3 at q=1, a normalized certificate cannot have
    D = S·∂_ℓ F + F T,
where S is a nonzero homogeneous quadratic and ℓ is a nonzero constant direction entirely in the X block or entirely in the Y block. The linear T, quadratic S, direction and numerator can all have arbitrary complex coefficients. This does not rule out general degree-seven denominators or polars mixing X and Y. [Heraclitus's independent computation](https://github.com/eliottcassidy2000/math/blob/15b4971e062d2e36dc6b3bc0f0dace4f2dcf580e/research/heraclitus_hodge_eight_plane_degree_seven_coordinate_polar_obstruction_20261215.md) treats the six coordinate directions. The new check excludes *every* direction in either three-dimensional block, not just a finite sample of directions.

## A necessary condition with the numerator eliminated

Write J=(F_0,…,F_5). Since F defines a smooth projective hypersurface, these partials form a regular sequence and their relations are Koszul. The normalized equations [E1/E2](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/docs/01-certificates.md#one-denominator-and-the-normalized-equations) state N(F)=AD and D div N−N(D)∈(F). By subtracting the pair (F T, A T·Euler/6), we may take T=0: Euler's identity preserves E1, and the change in E2 vanishes modulo F, using homogeneity (deg N=8 and deg D=7). For D=S∂_ℓ F the tuple N−A S ℓ is a relation among the partials and so has all coordinates in J. Also D lies in J and F lies in J. Reducing E2 mod J therefore gives the necessary condition
    A S² (ℓ^t Hess(F) ℓ) = 0 in the degree-14 Jacobian quotient.

With ℓ in a pure block, the Hessian expression is Y-even. The Y-odd part of the necessary condition is therefore A P (ℓ^t Hess(F) ℓ)=0, where P is the even part of S². It is nonzero: writing S=S_even+S_odd, their squares can sum to zero only if the two parts are proportional with constant ±i, which their opposite parities forbid unless both are zero.

## Exact rank-one exclusion, not a generic rank inference

For either block index the six symmetric second partials by i≤j. Form the degree-14 Y-odd map from six Y-even quartic slots P_ij to Σ A F_ij P_ij modulo J. An allowed polar would give a nonzero rank-one tensor in its kernel: its coefficient across the six slots has entries ℓ_i² and 2ℓ_iℓ_j, and the same quartic P occurs in each. We relax P to any even quartic and those six coefficients to any nonzero vector.

Use the [pinned instance record](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec). Over F_101, the 6,006 partial-multiple columns of the Y-odd degree-14 matrix span dimension 5,052, its characteristic-zero Koszul dimension (subtract 954 degree-4 Koszul relations). Thus this part admits elimination over Z localized at 101, with a free quotient. Appending the 396 marked columns yields a 5,796 by 6,402 matrix and quotient rank 381 in each block. The 15-dimensional kernel is not zero, so the rank calculation alone would not suffice.

Write each kernel element as a six-by-66 matrix of linear forms in its 15 free coordinates. Its two-by-two minors span all 120 quadratic monomials in those coordinates mod 101 in both blocks. The script reaches full span after 30,031 minors in either block. Therefore even over the algebraic closure of F_101 the kernel contains no nonzero matrix of rank at most one.

To transfer to complex coefficients, the existence of projective vectors (six block coefficients and 66 quartic coefficients) with zero product in the quotient is a system over Q in a product of projective spaces. If it has a complex point it has an algebraic point. At a place above 101, scale each projective vector separately to be integral with at least one unit, and reduce; freeness of the eliminated quotient preserves the equation. This gives a forbidden nonzero rank-one matrix over the residue algebraic closure. No assumption of p-integral coefficients on the original certificate is necessary.

## Replay

Download the instance record pinned above and run the following with python-flint 0.9.0:
    python verify.py instance.rec X
    python verify.py instance.rec Y

```python
from flint import nmod_mat
import re,sys,time
p=101
s=2
direction={'X':-1,'Y':-2}[sys.argv[2]]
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
dirs=([0,1,2] if direction==-1 else [3,4,5] if direction==-2 else [direction])
HH=[deriv(G[i],j) for i in dirs for j in dirs if i<=j]
rows={key(t):i for i,t in enumerate(t for t in mon(D) if par(t)==1)}
columns=[(key(t),[(key(u),v) for u,v in g]) for i,g in enumerate(G) for t in mon(D-5) if par(t)^(i>=3)==1]
C=len(columns)
C2=sum(1 for i in range(6) for j in range(i+1,6) for t in mon(D-10) if par(t)^(i>=3)^(j>=3)==1)
C3=sum(1 for i in range(6) for j in range(i+1,6) for k in range(j+1,6) for t in mon(D-15) if par(t)^(i>=3)^(j>=3)^(k>=3)==1) if D>=15 else 0
A=(3,0,0,3,0,0)
columns += [(key(t)+key(A),[(key(u),v) for u,v in H]) for H in HH for t in mon(2*s) if par(t)==0]
M=nmod_mat(len(rows),len(columns),p)
for j,(t,P) in enumerate(columns):
 for u,c in P:M[rows[t+u],j]=c
print('prime',p,'dir',direction,'size',len(rows),len(columns),'J expected',C-C2+C3,'target',len(columns)-C,flush=True)
from itertools import combinations
R,r=M.rref()
piv=[]
for i in range(r):
 j=(piv[-1]+1 if piv else 0)
 while not R[i,j]: j+=1
 piv.append(j)
qr=[(i,j-C) for i,j in enumerate(piv) if j>=C]
jfree=sorted(set(range(C,len(columns)))-set(piv))
b=len(jfree); assert r-len(qr)==5052 and b==15; coord=[]
for j in range(C,len(columns)):
 if j in jfree: coord.append([int(x==j) for x in jfree])
 else:
  row=next(i for i,k in qr if k==j-C)
  coord.append([(-int(R[row,x]))%p for x in jfree])
print('kernel dimension',b,flush=True)
if not b:raise SystemExit(0)
basis={}
steps=0
def prod(a,c):
 return [a[i]*c[j]+(a[j]*c[i] if j!=i else 0) for i in range(b) for j in range(i,b)]
def add(a):
 for i in range(len(a)):
  if not a[i]:continue
  if i in basis:
   u=a[i]; row=basis[i]
   for j in range(i+1,len(a)): a[j]=(a[j]-u*row[j])%p
  else:
   u=pow(a[i],-1,p);basis[i]=[(x*u)%p for x in a];break
L=(len(columns)-C)//6
for r1,r2 in combinations(range(6),2):
 for i,j in combinations(range(L),2):
  u=prod(coord[r1*L+i],coord[r2*L+j]);v=prod(coord[r1*L+j],coord[r2*L+i]);
  add([(x-y)%p for x,y in zip(u,v)]); steps+=1
  if len(basis)==b*(b+1)//2:
   print('all quadratic monomials spanned after',steps,'minors',flush=True);raise SystemExit(0)
raise AssertionError(('minor quadratic span',len(basis),'of',b*(b+1)//2))
```

This is an exact partial exclusion for the atlas target. No certificate or unrestricted minimum-degree improvement follows.
