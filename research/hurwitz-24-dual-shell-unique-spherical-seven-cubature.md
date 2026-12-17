# 24 + 24: completing the Hurwitz shell, with unique line weights

The [first three-frame result](https://github.com/eliottcassidy2000/numerology/blob/1674e0a9c6aa2d770c13712973cb502e37ddded2/24/hurwitz-three-frames-contact-recovery-and-mondrian-slices.md) uses the 24 Hurwitz units as 12 antipodal lines for recovering a quadratic form. The same vertices are a spherical 5-design but fail at degree 6. Adding the 24 vertices of the dual 24-cell in the same coordinates repairs **degrees 6 and 7**, and the repair is rigid: **every antipodal full-degree-6 rule on these 48 sites gives each of the 24 lines weight 1/24**, even if signed and unequal weights are allowed at the outset. No degree-8 rule exists on this carrier, even without antipodal restrictions on its weights. The 48 normalized directions are those of the short and long roots of F₄.

## Sites and the 24/24 contrast

Use short sites A={±e_i} and H={(±1,±1,±1,±1)/2}, and long sites B={(±e_i±e_j)/√2 : i<j}. The short shell is A∪H, with 24 sites; B separately has 24. The two shells are independently sign- and permutation-invariant. Write a,h,b for their aggregated axes, half-sign and long weights. For the uniform short shell the coordinate sixth moment is 3/32, exceeding the sphere's 5/64 by 1/64; for the uniform long shell it is 1/16, below by the same amount.

Averaging the complete 48 sites gives a=1/6, h=1/3, b=1/2. The distinct moments at total degree 6, up to permutation, are

    x_i⁶ : 5/64      x_i⁴ x_j² : 1/64      x_i² x_j² x_k² : 1/192.

These are the uniform moments on S³; the lower even-degree moments follow by multiplication by a power of Σx_i²=1 and expansion, or by direct substitution. All other monomials through degree 7 are zero by symmetry. The exact sphere moments come from independent real Gaussian coordinates separated into radius and uniform direction.

## Rigidity without assuming equal frame weights

1. On the eight half-sign lines any antipodally balanced weight distribution is a function on the sign group modulo global sign. Testing x_i x_j x_k² with k distinct from i,j annihilates every axis and long site and reads the corresponding two-sign character. Testing x₁x₂x₃x₄ reads the four-sign character. The sphere values are zero. These seven characters are all nontrivial characters on the half-sign line group, so every half-sign line has the same weight.
2. Now x_i x_j isolates the difference of the two long line weights in the support pair {i,j} (the half contribution vanishes). Put L_ij for their combined weight. The moment x_i²x_j² gives h/16+L_ij/4=1/24. The moment x_i⁴x_j² gives h/64+L_ij/8=1/64. These force h=1/3 and L_ij=1/12 for each pair. The x_i² equation then forces each axis line weight to be 1/24 as well.
3. At degree 8, the product x₁²x₂²x₃²x₄² reads h/256=1/768; the sphere has 1/1920. Any possibly non-antipodal exact degree-8 rule could be symmetrized under x↦−x without changing exactness and would contradict this forced degree-6 weight.

The fact that both groups of sites have size 24 is not what proves the completion: the sign characters and the opposite sixth-moment biases do. For the [24-piece perfect Mondrian rectangle](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle), equal areas likewise do not give all the identities needed to close a tiling. There the tests are contact/slice constraints, not these rotational moments. The sharp cubature statement neither constructs a new tiling nor changes the numerical minimum-piece report.

## Exact moment replay

```python
from fractions import Fraction as F
from itertools import product,combinations
from math import factorial
P=[(1,tuple(s if i==j else 0 for i in range(4))) for j in range(4) for s in [-1,1]]
P += [(4,s) for s in product([-1,1],repeat=4)]
P += [(2,tuple(a if i==j else b if i==k else 0 for i in range(4))) for j,k in combinations(range(4),2) for a,b in product([-1,1],repeat=2)]
assert len(P)==48
def mom(e):
 n=sum(e)
 if any(a%2 for a in e):return F(0),F(0)
 from math import prod
 m=sum(F(prod(x**a for x,a in zip(X,e)),d**(n//2)) for d,X in P)/48
 v=F(prod(prod(range(1,a,2)) for a in e),prod(range(4,4+n,2)))
 return m,v
z=[e for e in product(range(8),repeat=4) if sum(e)<=7]
assert len(z)==330
assert all(m==r for m,r in map(mom,z))
assert mom((2,2,2,2))==(F(1,768),F(1,1920))
print(len(z),mom((2,2,2,2)))
```
