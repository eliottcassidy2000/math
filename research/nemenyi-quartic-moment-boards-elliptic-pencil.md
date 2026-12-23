# Every distinct quartic bimagic board yields a nine-point cubic pencil

At degree four the obstruction of [the degree-five theorem](nemenyi-no-distinct-high-moment-boards-degree-five-plus.md) lands exactly at the next Cayley–Bacharach threshold, rather than a conic.

Let a 4×4 real board have pairwise distinct entries and equal row and column moments through degree two. Its dual points R_i,C_j and O=[0:1:0] from the [split-pencil identity](nemenyi-scalar-magic-board-dual-line-pencil.md) carry a signed cubic evaluation dependency, all nine weights nonzero. No five are collinear by the same argument as in the degree-five theorem. If eight lie on a conic, then the ninth does too (multiply its quadratic equation by a homogeneous linear form nonzero at the remaining point). The identical conic exclusion from the degree-five argument applies already at d=4: the two graph types force constant row slopes or at most two possible slopes. Thus no eight are conconic.

Couvreur [Proposition 9.1](https://arxiv.org/abs/0905.2345) at m=3 now gives a complete intersection of two cubics without common component. Every eight points have independent cubic evaluations by Proposition 8.2, so the nine points' evaluation matrix has rank precisely eight and the space of cubics vanishing on them has dimension two. Bezout implies all nine basepoints are simple transverse intersections. The pencil therefore has smooth general member (Bertini away from basepoints; transversality at them), a plane cubic of genus one.

## Explicit rational example and good reduction certificate

The earlier [orthogonal board](nemenyi-quartic-rough-trade-bimagic-orthogonal-dictionary.md) has entries

```
 105  -75  -99    69
  29  125  -39  -115
   5  -91  141   -55
-139   41   -3   101
```

The eight (a,b)=(-e3,e4) pairs of its centered row and column polynomials are
```
(-31320,53794125),(-132440,16258125),
(-627800,3528525),(528808,1726797),
(501160,-2116275),(-282200,34978125),
(-591192,-1633203),(109480,44078925).
```
Together with O these define the pencil over Q. Order the ten cubic monomials as Z³,BZ²,B²Z,B³,AZ²,ABZ,AB²,A²Z,A²B,A³. Choose the unique rational cubic whose A²B coefficient is one and A³ coefficient zero. Its nine-point evaluation matrix mod101 has pivots at columns 0,...,7 (zero based); its mod101 coefficients are
```
74,4,34,0,50,97,0,71,1,0.
```
The rational linear equations have rank eight as above; the same pivot minor is invertible mod101, so the rational cubic reduces to this vector. Rank of the 18 degree-four polynomials formed by multiplying its three quadratic partial derivatives by the six degree-two monomials is 15 over F101. They span the whole degree-four homogeneous polynomial space. A projective singular point over the algebraic closure would annihilate this whole space, impossible. Thus this particular cubic is smooth over F101 and hence over Q. Its nine rational points give an elliptic curve after choosing O as identity (no flex assumption is required).

A small replay for the modular certificate:
```python
p=101
points=[(-31320,53794125,1),(-132440,16258125,1),
        (-627800,3528525,1),(528808,1726797,1),
        (501160,-2116275,1),(-282200,34978125,1),
        (-591192,-1633203,1),(109480,44078925,1),(0,1,0)]
def mon(d):
    return [(i,j,d-i-j) for i in range(d+1) for j in range(d-i+1)]
def rref(M):
    M=[[x%p for x in r] for r in M]; row=0; piv=[]
    for j in range(len(M[0])):
        k=next((k for k in range(row,len(M)) if M[k][j]),None)
        if k is None: continue
        M[row],M[k]=M[k],M[row]
        inv=pow(M[row][j],-1,p); M[row]=[x*inv%p for x in M[row]]
        for k in range(len(M)):
            if k!=row:
                c=M[k][j]; M[k]=[(x-c*y)%p for x,y in zip(M[k],M[row])]
        piv.append(j); row+=1
        if row==len(M): break
    return M,piv
from math import prod
M=[[prod(pow(x,e,p) for x,e in zip(v,m))%p for m in mon(3)] for v in points]
R,piv=rref(M)
assert piv==list(range(8))
f=[-R[i][8]%p for i in range(8)]+[1,0]
assert f==[74,4,34,0,50,97,0,71,1,0]
mons=mon(4); bank=[]
for k in range(3):
    for a in mon(2):
        r=[0]*15
        for c,b in zip(f,mon(3)):
            if b[k]:
                u=tuple(a[i]+b[i]-(i==k) for i in range(3))
                r[mons.index(u)]+=c*b[k]
        bank.append(r)
assert len(rref(bank)[1])==15
```

The three archive roots are [Jelonek elliptic trisection lens](https://github.com/eliottcassidy2000/math/commit/f59582a7c6814c816b8815af46771fefe3fa3aa4), [weight-thirteen elliptic pencil](https://github.com/eliottcassidy2000/math/commit/3c6ad8b206def2c146111579cd73a11cff260a3c), and [nine-point Catalan rank replay](https://github.com/eliottcassidy2000/math/commit/e5a00387cc9de70c776ce837cde946e6d3cb1a59). This is an honest elliptic-curve interpretation of the surviving complete quartic carrier, not a proof of BSD or a prime-gap conjecture.
