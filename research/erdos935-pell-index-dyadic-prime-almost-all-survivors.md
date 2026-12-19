# A single odd prime factor accounts for all but a thinner class of possible Pell indices

Let S(Y) count j≤Y on the residual twice-prime rail with q_(4j) of prime squarefree kernel. Then
$$
S(Y)\ll Y/\log Y.
$$
More precisely, except for
$$
O\left(\frac{Y}{(\log Y)^{43/40}(\log\log Y)^{1/8}}\right)
$$
possible indices and the O(log Y) pure powers of two, any such j is a power of two times an odd prime. This does not show that these prime-index families actually survive. It is a result on the residual Pell index, not on all #935 outliers.

## Reduction: a least small prime must come from a named dyadic term

Work in J≤j<2J. Put j=d w, with d a power of two and w odd. Ignore d>J^{1/8}, which costs O(J^{7/8}) by a geometric sum. By the [uniform square-gap and exceptional dyadic base test](https://github.com/eliottcassidy2000/math/blob/079e1c852ce8c215a04993011e3d30d9b01eff70/research/erdos935-pell-uniform-square-gap-with-dyadic-base-exceptions.md), if the least odd factor ℓ of j is at most c₁√J (any sufficiently small fixed c₁ works), then it must divide q_(4d). The [effective height exclusion](https://github.com/eliottcassidy2000/math/blob/5e5160811e5c3bc8512854d4fc8c1c52cd9af22f/research/erdos935-twice-prime-pell-rail-uniform-roughness-and-factor-budget.md) also requires ℓ>z=c₂(log J)^{1/5}, with sufficiently small effective c₂. Each prime dividing q_(4d) is 1 modulo 16d by the split order test.

For these least-prime exceptions write j=dℓ u. The odd part u avoids all odd primes up to z, and avoids every odd prime outside 1 mod 16 up to Z=J^{1/32}, by the [two-scale divisor sieve](https://github.com/eliottcassidy2000/math/blob/b1b52260072081b929aa1fb93ae9b0feff951843/research/erdos935-twice-prime-pell-index-two-scale-sieve.md). Its interval length is J/(dℓ), at least a constant times J^{3/8}. Applying the same upper-bound sieve, now on u, gives
$$
O\left(\frac{J/(d\ell)}{(\log J)^{7/8}(\log z)^{1/8}}+J^{1/4}\right).
$$
For example take Selberg weights through R=J^{1/8}: the rounding cost is O(R²), and the expected logarithm of the divisor in the full normalization is at most (1+o(1))log Z<log R/2. Thus the truncated sieve denominator retains a fixed proportion of the Mertens product, exactly as in the cited proof. Removing 2 from the sieve only changes constants.

The key is the next reciprocal-sum bound:
$$
\sum_{d=2^a\le J^{1/8}}\frac1d\sum_{\substack{\ell\mid q_{4d}\\\ell>z}}\frac1\ell\ll 1/z.
$$
Indeed log q_(4d)≪d. For d≤z, there are O(d/log z) available primes and each reciprocal is at most 1/z. The O(log z) dyadic d's give O(1/z). For d>z every such prime is ≥16d+1, so the inner sum is O(1/log d); the dyadic tail is O(1/(z log z)). The number of pairs (d,ℓ) is O(J^{1/8}) even without smoothness, by the log-height bound and the geometric sum in d. The total rounding error is O(J^{3/8}). This proves that the number of least-prime exceptions is at most
$$
O\left(J/((\log J)^{43/40}(\log\log J)^{1/8})+J^{7/8}\right).
$$

## What remains when the least prime is large

If the odd part w has no prime ≤c₁√J, then for large J it is either 1, an odd prime, or a product of two odd primes counted with multiplicity. For the product case d≤2/c₁² and both primes lie between c₁√J and (2/c₁)√J. By the ordinary prime counting upper bound, this gives O(J/(log J)²) indices, smaller than the error above. The prime case costs O(J/log J) after summing over d≤J^{1/8}, and w=1 costs at most one per dyadic interval. Dyadic summation proves both claims.

Archive crosswalk: the [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) motivates conditioning on the named dyadic base before averaging. The historical [mixed-scale certificate](https://github.com/eliottcassidy2000/math/blob/90b87e55c59828a3cc8735fe110d2cca205377f2/01-canon/theorems/THM-694-multiscale-witness-composition.md) suggests different controls on the two sides of d=z; the [October clock obstruction](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894) suggests reading the least moving divisor separately from the fixed base; the [June Hurwitz–Markov–Pell carrier](https://github.com/eliottcassidy2000/math/commit/b6f47c89e5b1fc3dd52141b28659a6c0a7fbeeaf) suggested not merging distinct unit clocks before bounding their cross-cost. These are methodological analogies; the arithmetic inputs are listed above.
