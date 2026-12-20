# Lower deviation ledgers sharpen balanced endpoint bounds through depth 13

[Euler's common-loss upper ledger](https://github.com/eliottcassidy2000/math/blob/f0f5ba20b5579a87851ca33b3708c185ceb2d8f6/research/euler-gilbreath-path-adaptive-cap-bit-bounds-depth-thirteen.md) checks three named sites using the same loss vector. Keep a linear *lower* read as well. Then at a cap-one child the outward bound subtracts the inward lower bound even when that inward parent is not the high mark. The resulting real-cone bounds for min(d_L,d_R)/(M−apex) are:
```
depth    previous upper bound     upper and lower ledger
 10          400/27                    500/37
 11          875/43                     35/2
 12            35                      455/16
 13          1449/25                   5488/121
```
These are upper bounds, not assertions of sharpness for actual cones.

## Two ledgers on the same loss simplex

Write q(x) for distance to {0,M}. The relation z=|x−y| gives the three circle triangle inequalities among q(x),q(y),q(z): each is at most the sum of the other two. Suppose U,L are linear upper and lower forms in the true nonnegative loss vector. If y is the inward parent and x is being reconstructed, then
```
U_x = U_y+U_z;
L_x may be any one of 0, L_y−U_z, L_z−U_y.
```
If z is known to have cap bit 1 then q(x)+q(y)=q(z), so instead
```
U_x = U_z−L_y;
L_x may be either 0 or L_z−U_y.
```
At the new mark and sibling the upper and lower vectors coincide, since their deviations are known. Every candidate lower form is valid, so choosing one by any deterministic score preserves the comparison. The replay chooses maximum sum of a_i|a_i|, with ties in listed order. In particular it never takes the coordinatewise maximum of lower vectors, which would be invalid on mixtures.

Keep Euler's same-bit certification for a known bit-0 child: if U_x+U_y+U_z has every coefficient ≤T, or the sum of the three separate universal-site/ledger minima is ≤T, the parents are in the same half whenever δ<M/T. A cap-one child always forces opposite bits; the tests do not loosen this relation. Use T=20 in depth 10 and T=32 in depths 11–13. When δ≥M/T the normalized endpoint minimum is at most T/2. The zero-deficit case is the exact cap theorem. For fixed turns, every choice above is independent of the particular loss vector, so the endpoint upper pairs still form a convex hull of n+1 vectors. Test its vertices and the diagonal crossings.

## Exact replay

```python
from itertools import product
from fractions import Fraction as F
from math import comb
def cap(n,i):
    if not n: return 1
    N=max(i,n-i)-1
    return comb(N,N//2)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def pick(*forms): return max(forms,key=lambda v:sum(x*abs(x) for x in v))
def pairs(w,T):
    n=len(w); Z=(0,)*(n+1)
    U=[Z]; L=[Z]; bits=[1]; p=0
    for k,step in enumerate(w):
        m=p+step; s=2*p+1-m
        u=[Z]*(k+2); l=[Z]*(k+2); bt=[-1]*(k+2)
        u[m]=l[m]=tuple(int(r>k) for r in range(n+1))
        u[s]=l[s]=tuple(int(r==k) for r in range(n+1))
        bt[m]=1; bt[s]=0
        sides=([(i,i+1,i) for i in range(p-1,-1,-1)] +
               [(i,i-1,i-1) for i in range(p+2,k+2)])
        for i,j,h in sides:
            if bits[h]==1:
                u[i]=sub(U[h],l[j])
                l[i]=pick(Z,sub(L[h],u[j]))
                if bt[j]>=0: bt[i]=1-bt[j]
            else:
                u[i]=add(u[j],U[h])
                l[i]=pick(Z,sub(l[j],U[h]),sub(L[h],u[j]))
                if bits[h]==0 and bt[j]>=0 and (
                    max(add(add(u[i],u[j]),U[h]))<=T or
                    min(max(u[i]),cap(k+1,i))+min(max(u[j]),cap(k+1,j))
                       +min(max(U[h]),cap(k,h))<=T):
                    bt[i]=bt[j]
        U,L,bits,p=u,l,bt,m
    return list(zip(U[0],U[n]))
def bound(n,T):
    ans=F(T,2)
    for tail in product((0,1),repeat=n-1):
        V=pairs((0,)+tail,T)
        for x,y in V:
            ans=max(ans,min(x,y))
            for z,v in V:
                if (x-y)*(z-v)<0:
                    ans=max(ans,F(x*(v-z)+z*(x-y),x-y-z+v))
    return ans
assert [bound(n,T) for n,T in ((10,20),(11,32),(12,32),(13,32))] == [
    F(500,37),F(35,2),F(455,16),F(5488,121)]
```

Archive transfers: the [named-site cap law](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) supplies the universal fallback; the [partial bit theorem](https://github.com/eliottcassidy2000/math/blob/f34e67517c5d7a72dba00a70fa50c66c0adf290d/research/gilbreath-depth-nine-partial-cap-bits-bound-ten.md) keeps only certified bits; the [rooted atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the sign read attached to the named comparison. This does not exclude true prime gaps below the cap or prove Gilbreath's prime-2 wall.
