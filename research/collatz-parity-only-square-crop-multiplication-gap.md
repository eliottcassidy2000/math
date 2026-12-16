# Parity-only Collatz table crops have a genuine radius penalty

The [exact-cell square radius](https://github.com/eliottcassidy2000/math/blob/c4c87dab6f756753f32410c4f2b2770fb5c1e070/research/collatz-literal-square-cell-sharp-corner-radius.md) and the [unbalanced one-bit threshold decoder](https://github.com/eliottcassidy2000/math/blob/695c2868179c96398e391aa4cf55f7265b606d46/research/collatz-literal-first-wrap-one-bit-threshold-decoders.md) leave a separate question: what does reading only parity cost if all coordinates must stay in a square crop?

All candidate orders here are odd and all coordinates must be valid in their tables. For P=ij<2m, with m the smaller order, the parity of the entry relative to P is 1 precisely when that table wraps once. Thus two orders m<n can differ at such a query iff m≤P<n. In particular multiple adaptive queries cannot separate a pair when no product in the allowed crop lies in that interval.

## An exact infinite pair family on either rail

Take A≥6. Set d=8 for the plus rail and d=14 for the minus rail. Write
```
R=A(A−1)−(d−1),   m=R²−d,   n=m+4.
```
The odd R gives the required classes 1 and 3 mod 4 respectively. The optimal radius with exact entries is R; the optimal radius with only parity is **R+A**. The additive penalty is asymptotic to sqrt(R), hence to m^(1/4).

At radius R, the entry at (R,R) differs between m and n even though its parity agrees. A smaller radius has all products below m. For parity, suppose x,y≤R+A−1. Then xy<2m for A≥6 (R≥17 and (A−1)/R≤5/17), so only products in [R²−d,R²−d+3] could separate the orders. If x+y≤2R−1, AM–GM bounds the product by (R−1/2)²<R²−d. If x+y=2R, the deficit R²−xy is a square. Neither [5,8] nor [11,14] contains a square. If x+y≥2R+1 then both factors are at least R−A+2, and at fixed sum the product is smallest at the extreme allowed factor. The minimum over those sums is at sum 2R+1 and equals
```
(R+A−1)(R−A+2)=R²+2(A−1)−(d−1)>R²−d+3.
```
This excludes the entire crop. At radius R+A the factors R+A and R+1−A have product R²−(d−1), giving the desired difference. The common-address condition holds since R+A<m.

## Whole bands force a larger penalty

Take all orders in one residue class mod 4 in (R(R−1),R²], for a large integer R. There are R/4+O(1) such orders. One exact read at (R,R) identifies the order, at the minimum radius R. For parity identification the radius is at least **R+Omega(R^(2/3))**, even with adaptive queries.

To see this, put K=B−R, where B is the proposed radius, and assume 0≤K≤R/4 (otherwise the lower bound is immediate). Products in the crop cannot reach twice the least order for large R, so every distinguishing query is a threshold and each adjacent candidate pair needs a product in its own disjoint interval. A useful product P must lie in (R²−R,R²]. Because x,y≤R+K and xy>R²−R, both x and y are at least R−K. Write x=R+a,y=R+b, with |a|,|b|≤K. AM–GM gives a+b≥0, while P≤R² gives R(a+b)≤−ab≤K². So the number of candidate products in the whole strip is at most
```
(2K+1)(1+floor(K²/R)).
```
This must be at least R/4−O(1), forcing K=Omega(R^(2/3)). At K=0 all candidates are indistinguishable by parity: the only useful product is R², which wraps once for the entire band. No matching upper bound for the band penalty is claimed.

## A direct one-bit read for the supplied actual merger

For [Leibniz's plus trajectories from 51 and 49](https://github.com/eliottcassidy2000/math/blob/930029d283ec293d4457564a9743fbd18295c2da/research/collatz-distance-two-seeds-exact-endpoint-different-breaks.md), look after **one shortcut step on each path**, rather than after each path's next odd landing. The heights are 77 and 74, with orders 309 and 297. The one shared cell (17,18) has product 306, returning 306 and 9 respectively. Its parity separates the named histories at the minimum possible radius 18, below which every product is at most 289. The common terminal table cannot separate them at any radius. This is candidate discrimination, not recovery of either whole word or a fixed-location guarantee for an unknown pair.

The [exact versus noisy trace card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) motivates separating the spatial support of a read from the number of bits it returns. Here the extra obstruction is a gap in the multiplication table itself; adaptive choices within the same crop do not fill it.
