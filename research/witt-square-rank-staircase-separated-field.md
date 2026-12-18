# Exact weights near square ranks for two periodic Hasse blocks

Evaluate f(X,Y) of bidegree at most (s−1,s−1) at the graph (x,x^Q) in F_(Q²), with Q=p^d and s=p^r<Q as in the [first four weights](https://github.com/eliottcassidy2000/math/blob/1e379705b8db9573d4e7bb78c23190e7a47b693f/research/witt-two-periodic-hasse-blocks-third-fourth-hamming-weights.md). If **Q+1>2(s−1)²**, then for every 2≤h≤s and 0≤j≤2h−2 the generalized weight at rank m=h²−j is
```
d_m = Q² − (s−h)(Q+1) − j.
```
These bands cover **every rank** from 2 through s², because (h−1)²<m≤h². Rank one is Q²−(s−1)(Q+1). Every optimizing subspace in the stated field range has a Frobenius-symmetric common factor of bidegree (s−h,s−h).

## Proof

For a polynomial subspace V of dimension m≥2, let G be its polynomial gcd and G* its image under the involution that swaps variables and takes the Q-power on coefficients. Remove D=gcd(G,G*) of bidegree (u,u), leaving a square of bidegree (v,v), where v=s−1−u. The [coprime intersection argument](https://github.com/eliottcassidy2000/math/blob/1e379705b8db9573d4e7bb78c23190e7a47b693f/research/witt-two-periodic-hasse-blocks-third-fourth-hamming-weights.md) bounds common zero sites by u(Q+1)+2v². In detail, graph zeros of D cost at most u(Q+1) by its substituted degree; for gcd bidegree (a,b), the extra intersections G/D against its coprime conjugate, and two coprime combinations of V/G over the algebraic closure, cost at most (a−u)²+(b−u)²+2(s−1−a)(s−1−b)≤2v².

The residual has dimension at most (v+1)², so m>(h−1)² forces u≤s−h. If u<s−h, the bound u(Q+1)+2v² is strictly below (s−h)(Q+1) by field separation.

For u=s−h the residual square has bidegree (h−1,h−1). **Any 2h−1 distinct graph sites have independent evaluations on this square**: to isolate one site among them, split the other sites into two groups of size at most h−1, then multiply the linear factors X−a for the first group and Y−a^Q for the second. The product is nonzero at the chosen site since both projections are injective. Normalize and repeat for every chosen site. This also proves independence for every smaller set. As j+1≤2h−1, a codimension-j residual subspace has at most j common zeros outside D. This gives the asserted upper bound.

For equality, take D=∏(XY−c) over s−h distinct nonzero subfield scalars. It has (s−h)(Q+1) graph zeros on disjoint norm fibers. Impose vanishing at j arbitrary sites outside those fibers in the residual square. The independent constraints leave dimension h²−j and achieve the exact bound. The strict gap in the smaller-u case forces the factor degree in every extremizer.

For s=3, Q=9 already satisfies the separation condition, and the entire hierarchy is 61,69,70,71,77,78,79,80,81. The factorization counts actual marked sites, not just the univariate degree of a polynomial. This is local to one finite-field comparison, not cross-prime gluing.
