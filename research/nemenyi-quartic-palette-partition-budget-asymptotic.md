# The one-probe quartic palette budget is asymptotic to (6/π²)p log² p

In the [exact partition budget](https://github.com/eliottcassidy2000/math/blob/3da68c946c780444eea802e5558aca83d0069abf/research/hadamard-palette-quartic-one-probe-partition-budget.md), let R=(p−1)/2 and L=log R. The minimum generator count G(p) for one exact two-relator probability is
```
G(p) = (12R/π²) [ L² + 2L log L + 2(log(2√3)−1)L + o(L) ].
```
Thus a single numerical sample *of the exact probability* costs about (6/π²)p log²p generators. This is a different tradeoff from [many exact one-bit queries](https://github.com/eliottcassidy2000/math/blob/e50245b7acb6540f043e01680117af69919673ba/research/nemenyi-quartic-palette-group-testing-budget.md); it does not count draws needed to estimate the probability.

Let A=π√(2/3), let P(w) count partitions of weight at most w, and put W=w_R, the last of the first R sorted weights. By the [Hardy–Ramanujan formula](https://ramanujan.sirinudi.org/Volumes/published/ram36.html), the number at weight w is asymptotic to e^(A√w)/(4√3 w). Summing gives
```
P(w) ~ e^(A√w)/(2A√3 √w),
Σ_(j<w) P(j) ~ (2/A)√w P(w).
```
Both sums concentrate in an O(√w)-wide boundary layer: for j=w−t√w with bounded t≥0 the normalized exponential factor tends to e^(−At/2), whose integral is 2/A. For t growing, a uniform exponential bound follows from √w−√j≥(w−j)/(2√w) on j≥w/2; the remaining terms are exponentially smaller. This justifies both boundary-layer sums.

The last layer may be used only in part, but P(W−1)<R≤P(W) and P(W−1)∼P(W), so it cannot change the next constant. Inverting the display,
```
A√W = L + log L + log(2√3) + o(1).
```
Moreover the exact area identity for the first R sorted weights is
```
Σ_(i=1)^R w_i = RW − Σ_(j<W) P(j).
```
Its correction subtracts (2/A)√W per type at leading order. The harmonic exception costs only ceil(w_(R+1)/2)=O(L²), which is o(RL) and absent from all three displayed terms. Multiplying by eight generators per unit and substituting A²=2π²/3 gives the expansion.

The partition hierarchy thus leaves a visible log-log term and a lower-order packing credit, even though the exceptional Frobenius orbit costs nothing at these asymptotic scales. This concerns finite-palette reconstruction only.
