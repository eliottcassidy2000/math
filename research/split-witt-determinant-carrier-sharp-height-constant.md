# Sharp leading height of one integral determinant-squareclass carrier

[Hadamard's triangle compatibility](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9aaa6f7752e351c9d0aac463f0aef6e184cecf0d/sources/split-witt-determinant-squareclass-global-compatibility.md) gives the order sqrt(|D|) of the height for one signed squarefree determinant class. The sharp leading constant is 1/sqrt(2). Moreover the additive overhead cannot be uniformly bounded: it is at least order |D|^(1/6) along infinitely many squarefree classes, even with every determinant unit prescribed compatibly by D.

Let H(D) be the least entry sup norm of a primitive integral 2x2 matrix whose determinant squareclass is signed squarefree D. Then
```
sqrt(|D|/2) <= H(D) <= sqrt(|D|/2) + O(|D|^(1/4)),
```
and H(D)−sqrt(|D|/2) >= c |D|^(1/6) for some fixed c>0 on a positive proportion of squarefree D in large dyadic-height shells (for either sign). The construction for the upper bound has determinant exactly D, not D times a new square, and obtains primitivity from two consecutive entries.

## Near the determinant corner, using one marked congruence

It suffices to set N=|D| and negate one row when D<0. Put Q=floor sqrt(N/2), e=N−2Q², so 0<=e<=4Q+1. Set L=5, and let k be the first nonnegative integer with 2k²+e>=L(Q+k). It exists with k=O(sqrt Q), and for Q>=2 it is positive. Put
```
a=Q+k, r=2k²+e−L(Q+k), n=2Q−2k+L,
b=a−1, c=a−r, d=n−c+1.
```
Then N=an+r. The first crossing gives 0<=r<4k−2−L, the jump of the quadratic at k. In particular for large Q we have c between 1 and a, d positive, and d<=a since d=Q−3k+L+r+1. Consequently
```
det [[a,b],[-c,d]] = a(d+c−1)+(a−c)=an+r=N.
```
The gcd of a and b is one. This gives sup norm a=Q+O(sqrt Q) and the stated upper bound; finitely many small N are absorbed into the constant. The lower bound is simply |det|<=2H² and |det|>=|D|. A direct exact loop tested the construction through N=10^6 with Q>=100.

## Counting the unavoidable additive gap

Let R be large and group positive squarefree D with 2R²<=D<8R² by q=floor sqrt(D/2). Suppose H(D)<=sqrt(D/2)+K with 1<=K<<sqrt R. A primitive integer carrier in this window must have |det|=D, since the next possible magnitude in the class is 4D and 2H²<4D here. Likewise its two signed product terms must add in magnitude: subtracting could yield at most H², which is smaller than D. Write the four absolute entries as H−u_i. Because the deficit 2H²−D is O(R(K+1)), and loss in a product containing H−u_i is at least H u_i, every u_i=O(K+1). Thus
```
D=2H²−H S+P,  S=sum_i u_i, 0<=P<=O((K+1)²).
```
For fixed q and H in [q,q+K+2], the shell 2q²<=D<2(q+1)² has width O(R). Since P=O((K+1)²)=O(R), only O(1) values of the integer S can contribute. For each value there are O((K+1)²) possible D. Over all q and H this covers at most O(R(K+1)³) integers, even ignoring the squarefree restriction. A positive proportion of integers in [2R²,8R²) are squarefree, by summing the Möbius square-divisor identity (main term 6R² sum_mu(m)/m² with endpoint and tail O(R)). Choose K a sufficiently small constant times R^(1/3). A positive proportion of the squarefree classes cannot occur in the near-corner range. Negating a row gives the same results for negative D.

## Scope and archive lenses

* [Exact marked evaluation height loss](https://github.com/eliottcassidy2000/math/commit/ae5989cd697fb384aa3964dd33c45e76404275c1): the triangle determinant class is only one marked datum. The new leading constant prices it alone, not a prescribed section evaluation.
* [Nested determinant residue staircase](https://github.com/eliottcassidy2000/math/commit/5defa16948840b780503ca506d09ccbaadfae826): a congruence is carried through the construction rather than chosen anew from one local place to another. Here the remainder r is attached to the same top-row frame.
* [Signed-LRC squarefree collision census](https://github.com/eliottcassidy2000/math/commit/66942e011fc1712cda82434ba48ef07186161a4d): count viable integer reports after a structural filter. Here the near-maximal determinant shell constrains the defect sum, leaving only a small set of remainders even before demanding squarefreeness.

This prices a single free integral carrier for the full determinant squareclass. It does not bound an already prescribed rational projectivity, whose marked entries can impose additional height, nor construct an absolute shtuka.
