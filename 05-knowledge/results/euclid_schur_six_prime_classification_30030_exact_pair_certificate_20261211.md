# The six-prime Schur classification closes at radical 30030

All stable primary Schur aliases on circumferences with exactly six distinct prime factors are the old dilated order-30 doublets, occurring only when 30 divides the circumference. The new case is **radical 30030**. [Riemann's unrestricted existence theorem and finite core list](https://github.com/eliottcassidy2000/math/commit/9beea7f281b1533564f4a549fd6aabb23e9f9111) already strip the other six-prime cases and rule out unit common readings at 30030. We prove that the remaining nonunit readings there are also impossible. Thus the unrestricted shape problem's seven-core list drops to six; this does not claim a shape classification for arbitrary prime counts.

## Local lemma: the cheap adjacent pair must coincide

Take retained modulus B=2310, largest prime R=13. Work in a rescaled residue chart, with common nonzero reading in the B-root field and the R row centers in their cyclic phase order. The physical budget is BR. Adjacent phase centers are B/R apart; if two rows cost at most 2B together, their difference polynomial f, translated to its first occupied frequency, has degree at most W=floor(3B/R)=533. It is divisible by Phi_B. If f is nonzero, normalize its first coefficient to have absolute value at least one and choose its sign positive. For some physical offset u, its occupation cost is bounded below by
```
sum_j |f_j| * min(|Rj-u|, |Rj-u-B|).
```
Here one uncancelled coefficient requires at least that many contributions from the two rows. Because f_0 is nonzero, if the cost were <=2B, then u would lie in [−3B,2B].

Cover this interval by 73 bins of width at most 160. For each bin [a,b], let w_j be the minimum of the distances from Rj to [a,b] and [a+B,b+B]. This is a conservative coefficientwise lower bound valid for every u in the bin. Let P be the integer convolution matrix mapping a cofactor h to Phi_B*h. The certificate gives an integer vector z with common denominator D=1,000,000 satisfying
```
|z_j| <= D w_j,
(P^T z)_i = 0 for every i>=1,
(P^T z)_0 / D > 4620.
```
Hence the weighted absolute value sum for any f with h_0>=1 is above 4620, by exact dot product. Across all 73 bins the smallest verified rational bound is 16304000010/1000000 (>16304). No coefficient-height bound or floating-point acceptance test is needed. A numerical LP *suggests* z; the replay repairs the recurrence then checks all the inequalities and identities with integer arithmetic.

## The global endgame

Every adjacent pair costing <=2B must therefore have identical signed representations. If the common value is not a signed single root, each representation has at least two occupied sites. An identical adjacent pair costs at least B per shared site (the centers are B apart in physical units), so every adjacent pair costs at least 2B. Under the global budget, summing over the cyclic pairs forces equality in every pair. All aligned rows then coincide. Any shared phase alone costs at least B*floor(R²/4)>BR as the R centers run through the phase clock, contradiction. For unit readings, Riemann's separate exact-row test gives 31842>30030. The argument applies to the actual scaled block, so the pure divisor after stripping retains both signed moments, exactly as in the cited core list.

For non-special six-prime supports with largest prime >=23, R phi(B)>4B already strips by the generic two-window theorem. For the smaller largest primes the core enumeration leaves only 30030, 39270, 43890, 46410, 72930; the latter four were closed by the preceding unit checks. Therefore all six-prime shapes are now inherited from the classified five-prime family.

## Exact pair certificate replay (Python with SciPy as LP search only)

```python
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
import sys
phi=[1,1,0,-1,-1,-1,0,0,0,0,1,0,0,0,1,1,1,-1,-1,-1,0,0,1,0,0,-1,-1,-1,1,1,1,0,0,0,1,1,1,0,-1,-2,-2,-1,0,1,1,1,0,0,0,1,1,1,-1,-1,-1,1,1,1,-1,-1,-2,-1,-1,1,1,2,0,0,0,2,1,1,-1,-1,-2,-1,-1,2,2,1,-2,-2,-2,1,1,1,0,1,0,1,1,2,1,0,-3,-3,-2,0,1,2,1,0,-1,-1,0,1,1,0,0,0,1,1,2,1,0,-3,-3,-3,0,0,1,0,2,1,2,0,1,0,1,-2,-1,-1,2,1,1,-2,-1,-2,-1,-2,0,0,2,1,2,2,3,1,0,-2,-2,-2,-1,-1,0,0,0,0,0,0,0,0,0,1,1,1,1,2,1,0,-2,-2,-2,-1,-2,-1,0,2,1,1,0,1,0,0,-1,1,1,1,-1,0,0,1,-1,-2,-3,-1,-1,0,0,2,2,2,0,0,0,1,0,0,-1,-1,-1,0,0,0,-1,-2,-2,-1,0,1,2,2,2,1,1,1,1,-1,-2,-3,-2,-2,-1,-1,1,1,1,-1,0,1,3,1,0,-1,1,1,1,-1,-1,-2,-2,-3,-2,-1,1,1,1,1,2,2,2,1,0,-1,-2,-2,-1,0,0,0,-1,-1,-1,0,0,1,0,0,0,2,2,2,0,0,-1,-1,-3,-2,-1,1,0,0,-1,1,1,1,-1,0,0,1,0,1,1,2,0,-1,-2,-1,-2,-2,-2,0,1,2,1,1,1,1,0,0,0,0,0,0,0,0,0,-1,-1,-2,-2,-2,0,1,3,2,2,1,2,0,0,-2,-1,-2,-1,-2,1,1,2,-1,-1,-2,1,0,1,0,2,1,2,0,1,0,0,-3,-3,-3,0,1,2,1,1,0,0,0,1,1,0,-1,-1,0,1,2,1,0,-2,-3,-3,0,1,2,1,1,0,1,0,1,1,1,-2,-2,-2,1,2,2,-1,-1,-2,-1,-1,1,1,2,0,0,0,2,1,1,-1,-1,-2,-1,-1,1,1,1,-1,-1,-1,1,1,1,0,0,0,1,1,1,0,-1,-2,-2,-1,0,1,1,1,0,0,0,1,1,1,-1,-1,-1,0,0,1,0,0,-1,-1,-1,1,1,1,0,0,0,1,0,0,0,0,-1,-1,-1,0,1,1]
B=2310;R=13;W=3*B//R
P=sp.csc_matrix((np.tile(np.array(phi,dtype=float),W-len(phi)+2),
  (np.concatenate([np.arange(len(phi))+k for k in range(W-len(phi)+2)]),
   np.repeat(np.arange(W-len(phi)+2),len(phi)))),shape=(W+1,W-len(phi)+2))
l=P.shape[1]
Id=sp.eye(W+1,format='csc');A=sp.vstack([sp.hstack([P,-Id]),sp.hstack([-P,-Id])]).tocsc()
bounds=[(1.,1.)]+[(None,None)]*(l-1)+[(0,None)]*(W+1)
grid=R*np.arange(W+1); best=None; count=0; steps=160; D=10**6
for a in range(-3*B,2*B+1,steps):
 b=min(a+steps,2*B)
 w=np.minimum(np.maximum(0,np.maximum(a-grid,grid-b)),np.maximum(0,np.maximum(a+B-grid,grid-b-B)))
 rr=linprog(np.r_[np.zeros(l),w],A_ub=A,b_ub=np.zeros(A.shape[0]),bounds=bounds,method='highs')
 if not rr.success: print(rr.message);raise SystemExit(1)
 z=rr.ineqlin.marginals[W+1:]-rr.ineqlin.marginals[:W+1]
 value=sum(phi[j]*z[j] for j in range(len(phi)))
 if value<0:z=-z
 z=[0 if w[j]==0 else int(round(D*float(z[j])/2)) for j in range(W+1)]
 d=len(phi)-1
 left=list(range(1,l));right=[i+d for i in range(1,l)]
 if all(w[i]>0 for i in left):
  for i in reversed(range(1,l)): z[i]=-sum(phi[j]*z[i+j] for j in range(1,d+1))
 elif all(w[i]>0 for i in right):
  for i in range(1,l): z[i+d]=-sum(phi[j]*z[i+j] for j in range(d))
 else: raise AssertionError(("no pivot",a,b))
 for j in range(W+1): assert abs(z[j])<=D*int(w[j]),(a,b,j,z[j],w[j])
 for i in range(1,l): assert sum(phi[j]*z[i+j] for j in range(d+1))==0
 value=sum(phi[j]*z[j] for j in range(d+1))
 assert value>2*B*D,(a,b,value)
 count+=1
 if best is None or value<best:best=value;print('minimum update',a,b,best,flush=True)
print('EXACT',count,best,'/',D,flush=True)
```
