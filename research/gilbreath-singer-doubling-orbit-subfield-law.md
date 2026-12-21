# The Singer shore's doubling clocks come from its subfields

The [crown–planar difference set equivalence](https://github.com/eliottcassidy2000/math/blob/57f61dad641a31df35618c3b8b8a9df3ba940e57/research/gilbreath-odd-shore-crown-equivalence-planar-difference-set.md) fixes the order of the clock. For the classical [Singer construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4), the orbit sizes themselves have a subfield formula, including the observed partitions at shores 3, 5, 9, 17 and 33.

Let q=2^m and suppose 3 does not divide m. In G=F_(q^3)^*/F_q^*, mark the classes of nonzero trace-zero elements (trace to F_q). Let F(d) count marked classes fixed by the d-th iterate of doubling. The doubling action has period dividing 3m, so only divisors of 3m are needed. For k|m,
```
F(3k)=2^k+1;
F(k)=2 if k is even, and 0 if k is odd.
```

Proof. The natural embedding from F_(2^(3k))^*/F_(2^k)^* is injective since the two subfields intersect in F_(2^k). Its image is exactly the fixed group of doubling^(3k): both have size (2^(3k)-1)/(2^k-1). Indeed 2^m acts as either 2^k or 2^(2k) on that subfield, and gcd(2^(3k)-1,2^(2m)+2^m+1)=2^(2k)+2^k+1 (reduce 2^m to 2^k or 2^(2k) modulo 2^(3k)-1). On this fixed group the trace restricts to the trace from F_(2^(3k)) to F_(2^k). Its kernel has dimension two and yields exactly 2^k+1 projective points.

To be fixed by doubling^k, a representative x in that subfield must satisfy x^(2^k)=c x for some c in F_(2^k)^*. The triple iterate gives c^3=1. The eigenvalue c=1 gives only the unmarked identity class (trace x+x+x=x). Each of the other two cube roots, when they exist, gives exactly one marked class: the map x→x^(2^k−1) has image the norm-one group, hence contains c, and its fibers are cosets of the base field units. Their trace is x(1+c+c²)=0. The roots exist precisely for even k. This proves both formulas.

Möbius inversion gives exact period counts. The only periods not divisible by 3 are period two, one orbit if m is even. For each k|m the number of length-3k orbits is
```
(1/(3k)) sum_(j|k) μ(k/j) [2^j+1−2·1_(j even)].
```
For m a power of two: one length-3 orbit, one length-2 orbit if m≥2, no length-6 orbit, and for k=4,8,…,m exactly (2^k−2^(k/2))/(3k) orbits of length 3k. In particular m=8 predicts shore 257 with split 2+3+12+10×24. At m=5 inversion gives 3+15+15, exactly [the direct 1057-clock computation](https://github.com/eliottcassidy2000/math/blob/ac9b2efb1ab8a7579817f8c1a30e43963ad8b0f1/research/gilbreath-thirty-three-shore-clock-1057.md).

This is a forced partition for the trace construction, not a claim that every planar difference set is equivalent to it. No conclusion about prime gaps follows from this subgroup calculation.
