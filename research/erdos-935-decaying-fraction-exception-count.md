# A decaying retained-fraction estimate for Erdős 935(iii)

Fix a block length k≥3, 0≤δ<1, and c>0. Unconditionally the number of starts n∈[X,2X] whose block powerful part retains a fraction at least c X^(−δ) of the full product is
```
O_(k,c,δ)(X^((2+3δ)/5) (1+log X)^(1/5)).
```
At δ=0 the logarithm is unnecessary, recovering the [fixed-fraction dyadic-band bound](https://github.com/eliottcassidy2000/math/blob/8d07a01a5d55d1a8d1b24b4e1867c108bba0d1f2/research/erdos-935-one-pell-orbit-per-dyadic-band.md). Thus the retained fraction is at most X^(−δ) outside a power-saving exceptional set for every fixed δ<1. This does not resolve the pointwise limit.

Proof: put a_i=(n+i)/B₂(n+i), a squarefree factor coprime to the retained part. By the bounded [periodic conversion](https://github.com/eliottcassidy2000/math/blob/b4e1adf745ace796e87df19c736398377bee3dce/research/erdos-367-935-exact-periodic-powerful-part-correction.md), the hypothesis implies ∏ a_i≤K X^δ, with K fixed. Write each n+i=a_i b_i³ u_i² with b_i squarefree. If either of the first two b_i>Y, count that term alone: for each a≤K X^δ and b>Y there are at most O(sqrt(X/a) b^(−3/2)) possible positive u, from the upper endpoint of the interval. Summing gives O(X^((1+δ)/2)/sqrt(Y)). For the remaining starts b_0,b_1≤Y. There are O(X^δ (1+log X)) possible ordered (a_0,a_1), by the product bound and the harmonic sum, and at most Y² ordered (b_0,b_1). For each choice, the squarefree coefficients A=a_0b_0 and B=a_1b_1 determine n=A v² and n+1=B w². They are coprime for every actual solution. The cited unit-spacing argument gives at most one start in [X,2X] for this pair. Thus the small-core count is O(X^δ (1+log X)Y²). Balancing gives Y=X^((1−δ)/5)/(1+log X)^(2/5), establishing the bound for sufficiently large X. When δ=0 the cofactor bank is fixed and Y=X^(1/5) suffices.

This extends the local Pell ledger to a growing bank of exponent-one factors while preserving the marked product constraint. It is not the stronger shared all-start bound of #367 and #935(i).
