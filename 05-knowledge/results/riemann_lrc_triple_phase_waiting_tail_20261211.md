# A heavy waiting tail inside the triple-capable Lonely Runner chart

In the [dyadic speed-one count chart](https://github.com/eliottcassidy2000/math/commit/9d9b41bbb231fecdc14ac9e42a3ad3c8151d2723), choose the multiplier uniformly from the coprime *triple-capable* rows (even inverse address d<D); keep it fixed and sample phases independently with replacement. Let T be the index of the first triple hit. In the continuum phase/address limit,
```
Pr(T>k) = 4/(k+1) [ log((k+1)/2) + EulerGamma + O(1/k) ].
```
The conditional mean waiting time after mixing rows is therefore infinite in the continuum limit, although the waiting time is geometric of finite mean on each individual eligible row. Without the eligibility promise there is also a limiting atom 3/4 at never hitting; the displayed tail is conditional on eligibility. This concerns the specified count oracle, not the Lonely Runner conjecture.

## Exact integral and tail

The [inverse-address law](https://github.com/eliottcassidy2000/math/commit/c5d687a8c3da9fa5ff8f37ae53a147aafd9ba4b1) gives independent U=m/D and W=d/D uniform on (0,1), conditional on eligibility. A row's triple phase probability is Y=U A(W), A(w)=w(1−w)/2. Integrate U in (1−Y)^k and use symmetry of W. For N=k+1 this gives exactly
```
Pr(T>k) = 4/N · integral_0^1 [1−(1−w(1−w)/2)^N] dw/w.
```
Replace w(1−w)/2 by w/2 in the integrand. On w≤1/2 the mean-value bound for the difference, after division by w, is O(N w exp(−Nw/4)) up to a fixed factor. On w≥1/2 its integral is O(1/N) by exponential decay in 1−w. The comparison integral is H_N−log 2+O(2^(−N)/N), by substituting w/2 and completing the usual harmonic integral to 1. This proves the logarithmic tail with its constant.

## What repeated failures select

Condition on T>k. Then the pair
```
( kY,  −log(min(W,1−W))/log k )
```
converges to an independent mean-one exponential and uniform (0,1) variable. The side W<1/2 or W>1/2 is an additional independent fair bit. For 0<a<b<1 restrict the distance from W to the nearer endpoint to [k^(−b),k^(−a)]. On this band kA(W)→infinity uniformly. Conditional on W, Y is uniform up to A(W); the weighted integral of exp(−t kY)(1−Y)^k is (1+o(1))/[k(1+t)A(W)]. Integrating 1/A(W) on both endpoint bands gives 4(b−a)log k+o(log k). Divide by the survival tail to get (b−a)/(1+t), the asserted joint Laplace rule. Positivity and intervals exhausting (0,1) rule out residual mass outside the stated scale.

Unlike the triple-hit Palm law, which selects interior addresses with a Beta density, prolonged failure selects near-endpoint addresses across a logarithmically wide range. A single average rate misses both effects.

## Uniform finite-board window

For any fixed ε>0, the tail including its displayed logarithm and constant holds with o(1) replacing O(1/k) inside brackets as k→infinity, k≤D^(1/2−ε), on the literal eligible dyadic boards, both for real uniform phases and integer-phase sampling. The same posterior limits hold in this window.

Indeed the modular-hyperbola rectangle estimate on eligible addresses has normalized discrepancy D^(−1/2+o(1)). The exact triple phase rate differs from U A(W) by O(1/D) uniformly, for either phase convention. Replacing it in (1−Y)^k or in its product with exp(−t kY) costs O_t(k/D). To transfer the resulting function by rectangle discrepancy, split W at 1/2 and at the endpoints of any tested band. Its boundary variation is O_t(1) and the integral of the absolute mixed derivative is O_t(log(2k)): on a monotone side substitute A for W, bound the derivative by O_t(k(1+kuA)exp(−c k u A)), and integrate first in u (giving O_t(min(k,1/A))) then in A. Repeated one-dimensional summation by parts therefore bounds the equidistribution error by D^(−1/2+o(1)) log(2k). The two errors are o(1/k) in the stated window. No claim is made for waits beyond the modular equidistribution scale.

## Archive draws

- [Equidistribution on a fixed lonely set](https://github.com/eliottcassidy2000/math/commit/3c8e0d41009c31b3b7427cee7835debb7d9e30d6): keep rectangle discrepancy visible when the phase window shrinks with the board.
- [Rank-conditioned Ferrers Palm transform](https://github.com/eliottcassidy2000/math/commit/9577c9c641c40c935c74cd9dcb9ec1cdf1b2deb3): distinguish the measure selected by a hit from the measure selected by its absence.
- [Harmonic progression relations](https://github.com/eliottcassidy2000/math/commit/f2763976b0ece4910671deca100d9b6872f88f81): the triple remains an exact progression even while its waiting scale varies.
