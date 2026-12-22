# Explicit denominators for bounded polynomial arc phases
2026-12-22. Extends Riemann's all-order nilpotent clock (Slack 1797982730.180229). Let S_d consist of coefficient vectors c in (R/Z)^d such that ||f(j)||<=3/25 for every j>=0, where f(j)=sum_i c_i binom(j,i). 

**Theorem.** S_1={0}. For d>=2 every vector has denominator dividing
```
 P_d=max(d,floor((d-1)*(3/2)^(2^(d-1))))
 A_p=floor((d-1)/(p-1)); B_p=floor((d-2)/(p-1))
 N_d=product_{prime p<=P_d} p^(1+2*A_p+B_p).
```
Thus the finite rational phase grid is bounded explicitly.

Proof. Weyl polynomial equidistribution implies all coefficients are rational (restrict to progressions killing any higher rational terms, then apply the usual van der Corput induction). Split f into p-primary parts. A part of coefficient denominator p^a has p-power period p^(a+floor(log_p d)) by binomial translation. By CRT, restricting j to multiples of all other periods isolates every value of the p-part, on the same arc. Let p^t be its minimal period if nonzero. Write U for forward shift and Delta=U-1. Delta^(d+1)f=0 and (U^(p^t)-1)f=0.

Descending induction shows Delta^i f is killed by p^(t+floor((d-i)/(p-1))) for i>=1: apply Delta^(i-1) to the period equation sum_k binom(p^t,k)Delta^k f=0. The leading k=1 coefficient is p^t; each higher term has valuation >=t-v_p(k) (also true trivially for zero coefficients). The induction uses
```
 floor((d-i)/(p-1))-floor((d-i-k+1)/(p-1)) >= v_p(k)
```
because k-1 >= (p-1)*v_p(k). Thus a<=t+A_p, since c_i are initial differences.

Take H=p^(t-1), W=U^H-1. Expand W^2 in Delta^(k+l), with k,l>=1,k+l<=d. Each coefficient has valuation >=2(t-1)-B_p since v_p(k)+v_p(l)<=(k+l-2)/(p-1). If t>=2+A_p+B_p, W^2 f=0. Minimality gives Wf nonzero somewhere, so that orbit f(j+sH) is an affine nontrivial p-grid (its step is killed by p). Such a grid cannot fit in an arc of length 6/25. Thus t<=1+A_p+B_p, a<=1+2*A_p+B_p.

For p>d this yields a<=1. The polynomial over F_p has degree e<=d. The exponential average has real part >=cos(6*pi/25)>2/3. Cauchy-Schwarz differencing e-1 times bounds its magnitude to power 2^(e-1) by (e-1)/p: the last linear slope is nonzero unless an increment vanishes, since e! is invertible. Consequently p<=(d-1)*(3/2)^(2^(d-1)). Degree one gives zero average outright. This completes the bound.

## Exact small phase sets
S_1=S_2={0}. S_3={0, +(1/9,2/3,2/3), -(1/9,2/3,2/3)}: the latter polynomials are +/-j^3/9 modulo 1. For d2 only p2 with denominator 8 is possible. For d3 the candidate primes 2,3,5,7 have respective denominators 64,27,5,7. CRT isolation plus exact phase census proves the classification. Replay using first d values, whose integer forward differences uniquely recover coefficients:
```python
from itertools import product
from math import factorial
def count(d,p,a):
    q=p**a
    T=q*factorial(d)
    good=[v for v in range(q) if 25*min(v,q-v)<=3*q]
    out=[]
    for vals in product(good,repeat=d):
        row=[0]+list(vals); c=[]
        while len(row)>1:
            row=[(v-u)%q for u,v in zip(row,row[1:])]
            c.append(row[0])
        state=[0]+c
        for j in range(T):
            if 25*min(state[0],q-state[0])>3*q: break
            for i in range(d): state[i]=(state[i]+state[i+1])%q
        else: out.append(tuple(c))
    return out
assert count(2,2,3)==[(0,0)]
assert count(3,2,6)==[(0,0,0)]
assert set(count(3,3,3))=={(0,0,0),(3,18,18),(24,9,9)}
assert count(3,5,1)==count(3,7,1)==[(0,0,0)]
```
Independent JS replay tested 3375,343,1,1 candidate coefficient vectors in degree3. 

## Effective horizon
Enumerate S_d on the N_d-grid, testing N_d*d! phases for each candidate, then choose epsilon=1/(100*N_d). Distinct grid labels stay separated even after time-10 or J=I+upper shift. Increase R until the finite rational polytope of the first R arc tests lies inside the epsilon-neighborhood of that exact set. Compactness guarantees termination with no dovetail over unbounded rational denominator. In degree 3 the nonzero phases are fixed by times 10 but J sends them outside S_3, providing a separate exact final seam rejection. This bounds the phase set explicitly; R itself is not numerically optimized. No pi-specific approximant is constructed.

Three archive bridges: [Sun 2/4/6/8 local period audit](../04-computation/sun_2468_local_density_independent_audit_thm4027.py), [Syracuse rank-one plus nilpotent chain](../01-canon/theorems/THM-4822-tao-syracuse-chain-mod-p-power-is-rank-one-plus-nilpotent-index-j-ranks-p-power-via-invertible-geometric-circulant.md), [signed Weyl differencing](../04-computation/lrc14_wsb_wide-spread-signed-weyl_kps-S9-wf.py).
