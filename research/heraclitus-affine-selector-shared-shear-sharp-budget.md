# Three marked axes force an extra shared affine repair

**Exact over all primes and residue extensions.** Let $d\ge1$ and let $I$ be a nonempty subset of the coordinate indices. For each $i\in I$, use the original coordinate forms $x_1,\ldots,x_d$ and the auxiliary forms

$$
  1+x_i,\qquad 1+x_i+x_j\quad(j\ne i).
$$
Each auxiliary gradient matrix is an integral, determinant-one shear (subtract its $i$-th row from every other row). A form supplies its gradient at a point only when its value there is nonzero. A single shared bank of integral affine forms repairs all these libraries, at every point and in every finite residue field, with the following sharp number of extra forms:

| Marked axes | Minimum |
| --- | ---: |
| One or two | $d-1$ |
| Three or more | $d$ |

All upper witnesses have coefficient height at most one. There are no density, normalization or boxed-height hypotheses on the lower bound. This is a separate shear family inspired by the [two dense integral examples](https://github.com/eliottcassidy2000/math/blob/cae88817e7bfe4bbdc2c2591b7d41605486db379/research/project11-affine-selectors-two-private-three-common-integral-repairs.md), not a reclassification of those examples.

## Proof

Away from $x_i=-1$, the $i$-th direction is available from $x_i$ or $1+x_i$. Each other nonzero coordinate gives its own direction, and for a missing coordinate $j$ the active row $e_i+e_j$ supplies the remaining direction. On $x_i=-1$ the auxiliary forms with $x_j=0$ vanish, and the surviving old gradients span exactly the nonzero coordinate directions. Thus a repair is needed only to span the missing directions on the named hyperplane.

At $-e_i$ the old rank is one, so at least $d-1$ extra forms are necessary. If that many are used, **every** added form is nonzero there. Work over $\mathbb F_2$. For an added form $c+g\cdot x$, activity at $-e_i$ means $g_i=1+c$. Thus all columns of the added gradient matrix indexed by marked axes are equal. If three axes are marked, after quotienting by the old direction $e_i$ at a marked point, at least two equal columns remain in the required square minor. It is singular. This proof permits arbitrary integer heights and arbitrary constants.

For one mark $i$, use $1+x_j$ for $j\ne i$. For two marks $i,k$, use $x_i+x_k$ and $1+x_j$ for $j\notin\{i,k\}$. If the other marked direction is missing on either hyperplane, the bridge has value $-1$ and projects to precisely that direction; if it is not missing, there is nothing to repair there. All remaining missing directions are supplied by the unit coordinate offsets. For at least three marks use all $d$ forms $1+x_j$.

The same proof gives the exact shared answer over $\mathbb F_2$ alone. It identifies which information must be shared: selecting a unit gradient separately on every chart does not provide one minimum-size selector bank across charts.

## The finite-field gap does not persist at large fields

Over a field with at least $2d-1$ elements, a common bank of $d-1$ *homogeneous* forms works even for every axis. Use the rows of a $\left(d-1\right)\times d$ Cauchy matrix, with entries $1/(a_r-b_j)$ for pairwise distinct parameters across the two lists. All square minors are nonzero by the Cauchy determinant identity. At a point of support size $s<d$, at most $s-1$ added values vanish: otherwise a nonsingular $s$-column minor would annihilate the nonzero support. At least $d-s$ active rows remain, any $d-s$ of which span the missing coordinates. Full support needs no repair. This is existence over one field at a time and does not give an integral bank of the same size at all primes.

In $d=3$, the exact answer for all three axes is three over $\mathbb F_2,\mathbb F_3$, and two over every larger finite field. The only size missed by the Cauchy bound is four. There use rows $(1,1,1)$ and $(1,\omega,\omega^2)$ with $\omega$ a primitive cube root. All entries and all two-row minors are nonzero, so the same argument applies. The $\mathbb F_3$ lower bound is the following complete two-form replay. It first keeps only affine forms active at all three axis points, identifying nonzero scalar multiples. Of the 11 classes, exactly nine unordered pairs repair the three axis points. None repairs the full union of the three hyperplanes.

```python
from itertools import product, combinations
p = 3
F = [v for v in product(range(p), repeat=4)
     if any(v[1:]) and next(z for z in v if z) == 1
     and all((v[0]-z)%p for z in v[1:])]
def good(bank,x):
    J = [j for j in range(3) if not x[j]]
    V = [[v[j+1] for j in J] for v in bank
         if (v[0]+sum(a*b for a,b in zip(v[1:],x)))%p]
    if not J: return True
    if len(J)==1: return any(v[0] for v in V)
    return len(V)==2 and (V[0][0]*V[1][1]-V[0][1]*V[1][0])%p != 0
X = [x for x in product(range(p), repeat=3) if p-1 in x]
axis = [x for x in X if x.count(0)==2]
P = [R for R in combinations(F,2) if all(good(R,x) for x in axis)]
assert (len(F),len(P),sum(all(good(R,x) for x in X) for R in P))==(11,9,0)
```

This is a finite-place unit and tangent result only. In particular no imported global height inequality, normalized forward/inverse column-bank hypothesis, Frobenius transport or geometric shtuka is identified by this family.
