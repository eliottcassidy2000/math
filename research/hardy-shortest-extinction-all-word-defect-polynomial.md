# All-word involution defects are graded by the number of split runs

In the abstract shortest-walk model, a **uniform shortest word**, with no recursive-tree restriction, has a different involution-defect law from [Shannon's recursive subfamily](https://github.com/eliottcassidy2000/math/blob/ffec3ae44ad7834b23554db2062ca0d5b50ff3d6/research/shannon-shortest-extinction-tree-defect-polynomial.md). Fix Q=G/G[2], q=|Q|, h=|G[2]|. Write I for the number of order-two hops and D=qh−q−I. Then for every fixed j≥1,
```
Pr(D≥j)=O_(Q,j)(h^(−j)).
```
Every fixed-order coefficient of the probability generating function is computable by the [shared-chart expansion](hardy-shortest-extinction-all-orders-fixed-quotient.md), with the coefficient at order h^(−j) a polynomial in z of degree at most j. Consequently a defect of two occurs only at second order or later among all shortest words, despite the first-order weight of defect two in the recursive subfamily.

## Why the grading is exact

Signed symbols in the shortest killed-set word are consecutive differences in the anchored Hamilton listing (up to the fixed reverse orientation in the listing bijection); their orders are unchanged by sign. Consecutive vertices in one shore differ by a nonzero element of G[2], making their hop an involution. Vertices in different shores cannot differ by an involution. If the listing has R monochromatic shore runs, there are exactly qh−R internal hops, so D=R−q exactly. Therefore every schedule in the previously proved expansion can be marked by z^L, with L its number of extra runs. The weighted composition tail for at least j extras is O_(Q,j)(h^(−j)), relative to the unsplit count. At fixed truncation order, the rational-function calculation is unchanged except for this marker. Divide by the specialization at z=1 to normalize. Since multiplication or division by a scalar series with nonzero constant term cannot increase the z-degree beyond the order index, the polynomial-degree assertion follows.

## Explicit second order at exponent four

Let G=C4^a × C2^m, s=2^a=q and h=2M. Put A=s−1 and B=(2s²−5s+6)/4. The unnormalized marked count divided by the no-split count is
```
1 + (A/M)z + (2Az + Bz²)/M² + O_s(M^(−3)).
```
This just grades the [four second-order mechanisms](hardy-exponent-four-shortest-extinction-second-shore-correction.md): the single split supplies 2A; the three-run shore and the two types of double split supply B. The remainder is in coefficient sum norm for |z|≤1, since its counts are nonnegative and the unmarked remainder estimates are absolute. In particular
```
Pr(D=0)=1−A/M+(A²−2A−B)/M²+O_s(M^(−3));
Pr(D=1)=A/M+(2A−A²)/M²+O_s(M^(−3));
Pr(D=2)=B/M²+O_s(M^(−3)).
```
For two shores this is Pr(D=1)=1/M+1/M²+O(M^(−3)) and Pr(D=2)=1/M²+O(M^(−3)); the corresponding recursive weights are both of first order. For four shores the mass on D=2 is 9/(2M²)+O(M^(−3)). These distributions are for abstract group walks, not physical prime-gap inverse tapes.
