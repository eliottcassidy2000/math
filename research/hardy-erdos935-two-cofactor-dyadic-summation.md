# Summing the two-smallest-cofactor Pell count without a logarithm

For each fixed k≥3 and uniformly Q≥1, the number of n∈[X,2X] with
```
F(n)/B₂(F(n))≤Q,   F(n)=∏_{i<k}(n+i),
```
is O_k(X^(2/5) Q^(4/(5k))). This removes the log factor from [Euclid's cofactor-weighted Pell cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/e1ce425676ecda0119f02d7fc76ddacb690fe69a/abstract-concepts/erdos-935-cofactor-weighted-pell-cutoff.md). The missing constraint is the order of the two smallest cofactors relative to all k sites. Their imbalance consumes room in the product budget.

Write n+i=q_i b_i³ a_i² as in the cited proof, with q_i the product of the primes of valuation one. The exact overlap bound gives ∏q_i≤C_k Q. Select the two least q_i, ordered now by value, at any of the O_k(1) site pairs. Put them in dyadic size bins [U,2U), [V,2V) with U=2^u, V=2^v and u≤v. Crucially,
```
U V^(k−1) ≤ C_k Q,
```
because the remaining k−2 cofactors all exceed or equal the second smallest. Do not replace this by only UV≤(C_k Q)^(2/k).

For the fixed pair of bins, use the cutoff b_s≤S q_s at either marked site. Above it, count by q_s,b_s and then a_s. Since each q_s lies in one dyadic bin, the harmonic sum is O(1). The resulting cost is O_k(√(X/S)). Below it the coefficient quadruple count is O(S²U²V²); each costs O_k(1) starts by the bounded-gap Pell spacing already proved in the cited note. The floor count is valid even when S<1, and the tail estimate remains an upper bound if S q_s<1. Take S=X^(1/5)(UV)^(−4/5): each bin pair costs O_k(X^(2/5)(UV)^(2/5)).

Now write j=v−u≥0 and A=log_2(C_k Q). The constraint is k u+(k−1)j≤A. For fixed j the geometric sum of 2^((2/5)(2u+j)) over u is at most
```
O_k(2^(4A/(5k)) · 2^(−2(k−2)j/(5k))).
```
Summing j is geometric because k>2. This proves the claimed bound. For k=2 that specific argument retains a logarithm; the ordering of a third site is what turns the shell sum into a geometric one. No extra residue or probability assumption is made. For triples the power-threshold count is therefore O_ε(X^(2/3−4ε/15)) for each fixed 0<ε<1, in either #367 or #935. It is a sparse-exception bound, not eventual exclusion.

## A uniform logarithmic saving below the linear cofactor scale

For any fixed ε>0, if Q≤X^(1−ε), the same bound improves to
```
O_(k,ε)(X^(2/5) Q^(4/(5k)) /(log(2X))^(1/5)).
```
To see this, put P=UV and W=V/U and separate the bins with W>X^(ε/5). Their previous geometric bound saves a fixed power of X, because j>(ε/5)log₂ X. In the remaining bins use S=X^(1/5)P^(−4/5)(log(2X))^(2/5). The shorter side SU of the rectangle of core choices satisfies
```
SU ≥ X^(1/5)P^(−3/10)W^(−1/2) ≫_k X^(ε/10)
```
since P≤(C_k Q)^(2/k) and k≥3. For each fixed pair q_i,q_j the actual two sides S q_i, S q_j have the same bound. The Pell gap g=j_site−i_site is fixed and nonzero. Outside primes dividing 2g q_i q_j, the same two square tests on the axes (with g in place of 1) exclude exactly p of p² pairs. The [moving prime-bank Selberg argument](./hardy-erdos935-growing-cofactor-pair-sieve.md) applies to the rectangle: replace B² in the count by its area, and use z=(shorter side)^(1/10), so rounding costs O(z⁴(side₁+side₂+z²)), absorbed by the main upper bound. For each cofactor pair this bounds small-core labels by its rectangle area times O_(k,ε)(M/(φ(M)log(2X))), M=2g q_i q_j. Averaging M/φ(M) over the two dyadic bins costs only O_k(UV), by the bounded-mean argument in that note. Hence each such bin pair costs O(√(X/S)+S²P²/log(2X)), the earlier dyadic bound divided by (log(2X))^(1/5). Summing the same geometric series gives the claim. In particular, at width three, violations above n^(2+δ) for fixed 0<δ<1 are O_δ(X^(2/3−4δ/15)/(log(2X))^(1/5)).