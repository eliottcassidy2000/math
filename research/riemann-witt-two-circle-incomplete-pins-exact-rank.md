# Two incomplete Hasse circles have one exact compatibility test

The [circle-peeling theorem](https://github.com/eliottcassidy2000/math/blob/900e422da074da9d890687d35277c89691a20a0f/research/witt-two-block-circle-peeling-exact-named-rank.md) starts with enough named sites to determine a whole circle restriction. If both circles are one read short, there can still be a joint dependency. Here is the exact test.

Work over k=F_(Q²) in P¹×P¹ with restriction space H⁰(O(a,b)), where a,b≥1, and put d=a+b. Let C₁,C₂ be distinct smooth (1,1) circles. Let D=C₁∩C₂ be the **scheme** of length two, retaining tangent multiplicity when applicable. On circle i let S_i be the named sites, and let U_i be the subspace of its sections of O(d) vanishing on those sites. Through the ambient line bundle identify their restrictions U_i|D inside the same two-dimensional k-space. Then the rank of the ambient reads on S₁∪S₂ is exactly
```
min(|S₁|,d+1) + min(|S₂|,d+1) − 2 + dim(U₁|D + U₂|D).
```
In particular, if each circle has exactly d sites and neither set meets D, these two restrictions are nonzero lines. The reads have full rank 2d iff the lines are different; if the lines agree the rank is 2d−1. This tests the intersection even when none of its geometric points is a named site.

## Proof

On the two circles separately the evaluation rank is the usual projective-line rank. A pair of circle sections comes from an ambient section exactly when the two restrictions to D agree. Indeed the gluing sequence for the two Cartier divisors first identifies sections on their union with pairs agreeing on the scheme intersection. The obstruction to lifting from the union is H¹(P¹×P¹,O(a−2,b−2))=0 by the product cohomology formula (both degrees are at least −1). The difference map to D is onto since d≥2. On the kernel of the separate evaluations, its image is U₁|D+U₂|D. Subtracting the two compatibility constraints and adding back that image dimension gives the formula. This argument allows common named sites: the agreeing pairs already force the two copies to read the same, so passing back to the union does not change rank.

## Concentric norm circles: products of the named points

Let C_i have equation XY=t_i, with t_i∈F_Q^× distinct, and take d finite affine sites on each circle, identified with their nonzero X coordinates. The intersection D consists of (0,∞) and (∞,0), even though the two circles have no common affine sites. Parametrize by [u:v] ↦ ([u:v],[t_i v:u]). The unique vanishing section pulls back to the monic polynomial ∏_(x∈S_i)(X−x). Its values in common ambient trivializations of O(a,b) at D are proportional to
```
((-1)^d t_i^(−b) ∏_(x∈S_i)x, 1).
```
Indeed at (0,∞) the chosen Y homogeneous representative is scaled by t_i; at (∞,0) it is not. Thus the two incomplete banks lose one rank **exactly** when the two marked products divided by t_i^b agree. In the symmetric case a=b their ratio to t_i^b is a norm-one element.

Example: for Q=5, a=b=2, choose four sites from each of the two six-site circles. The product groups are cosets of the cyclic norm-one group of order six. Among the fifteen choices on a circle, three product classes occur three times and three occur twice. The heavier classes agree across the circles, giving **39 dependent pairs** of four-site selections out of 225. Indeed write x=u_i ζ^j with ζ a generator of the norm-one group. The two-point complement has sums j+j′ with 3 choices at odd residues and 2 at even residues modulo 6; the total of all six residues is odd, so the four-site exponent has the reverse parity preference. The multiplier u_i⁴/t_i²=(u_i^(1−Q))² is a square in the norm-one group and therefore preserves the two multiplicities. The count is 3·3²+3·2²=39.

This is a local marked rank calculation, not an integral-height or cross-prime comparison.
