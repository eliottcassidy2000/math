# What the Mersenne edge can contribute to the rare-doubling pole

The [primitive-return partition law](https://github.com/eliottcassidy2000/math/blob/1b67cfadb31235ebc0ab9f1696ebdddf0d218ece/research/riemann-gilbreath-prefix-primitive-return-mersenne-partitions.md) answers an edge question about the [flat rare-doubling rate defect](https://github.com/eliottcassidy2000/math/blob/1efa124036afdc2e9999284607e8efdb537dabea/research/gilbreath-rare-doubling-flat-error-log-square-and-bulk-tilt.md). It gives a positive unsigned contribution at the same leading log-square scale, but does not control the signed cancellation that determines the pole shift. In particular, two fixed deficit levels are much smaller.

Let p be the doubling probability, u=1−p, L=log(1/p), c=log 2, and evaluate at the nominal pole z₀=1/(1−p/2). An excursion of length m with k doublings has weight
```
(p/u)^k (u z₀)^m.
```
Take k=floor(L/c)+O(1). Throughout the primitive-return support, 0≤m≤2^k+k−1, so the factor (u z₀)^m stays between two positive constants independent of p. Thus this is a direct count of actual primitive returns, not an approximation by a formal Taylor coefficient.

## A near-longest edge block

For cutoff D=floor(2^(δk)/4), with any fixed 0<δ≤1, every deficit from 0 through D is in the unrestricted partition regime. Write B(D) for the number of Mersenne partitions of all integers from 0 to D. The exact count satisfies
```
log B(D) = log(D)^2/(2c) − log(D) log log(D)/c + O(log D).
```
Proof: set J=floor(log₂(D+1)), and list the parts w_j=2^j−1 for 1≤j≤J. Integer multiplicity vectors in the weighted simplex of budget D are counted by B(D). Taking lower integer corners of continuous points shows the simplex volume D^J/(J!∏w_j) is a lower bound. Attaching a half-open unit cube to each integer point shows the volume with budget D+Σw_j≤3D+2 is an upper bound. Taking logs and using log ∏w_j=cJ(J+1)/2+O(1) proves the estimate.

Consequently the weighted total of that block is
```
log(weight) = −(1−δ²/2)L²/c − δ L log L/c + O_δ(L).
```
At δ=1 this is −L²/(2c)−L log L/c+O(L). For any fixed pair of adjacent deficit *levels*, the partition counts are independent of k for large k; their combined log weight is only −L²/c+O(L). More generally an edge band of sublinear exponential width (δ<1) loses a nonzero part of the leading log-square scale. Therefore adjacent fixed levels cannot by themselves witness a rate defect at the current log-square envelope scale, even before testing signs.

This neither proves that the true shift has that envelope order nor rules out a lower bound from the *full* nonlinear accounting. The excursion weights above are positive in the return series. The signed pole comparison involves the other contributions needed to compare the full renewal function with 1, so subtracting neighboring positive counts does not give its sign. A lower bound must control that compensation, or show directly that the full residual at z₀ has a sign.
