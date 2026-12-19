# Typical growing-width seam, exact Gaussian variance, and gap to the maximum

Euler's [growing-width sharp conversion](https://github.com/eliottcassidy2000/math/blob/01d2d5c029eaa681cd0b5222fa24e77f3a47dde0/research/erdos-powerful-block-growing-width-sharp-conversion.md) gives the maximal ratio C_k= max_n Q_k(n)/P_k(n), with log C_k=k log k−c k+o(k) and c=Σ_p log p [1/p²+1/(p(p−1))]. Here take n uniform on the exact CRT period, and write L_k=log(Q_k/P_k). As k→∞,
```
E L_k = k log k − (c+γ+1−log 2)k + o(k),
Var L_k ~ (9 log 2 − 4 − log(2π)) k log k,
(L_k−E L_k)/sqrt(Var L_k) ⇒ N(0,1).
```
Thus the typical conversion sits (γ+1−log 2)k+o(k) in log below the extremal class, with much smaller fluctuations. The same limits hold distributionally for uniform empirical starts in [N,2N] whenever k→∞ and k≤(1/2−ε)log N, with the CRT mean and variance used for centering and scaling. In particular this covers the scale k≈α log N/log log N from the extremal conversion threshold.

## Exact mean by two prime ranges

Write L_k=Σ_(p<k) Z_p log p using the [marked repeated-prime seam](https://github.com/eliottcassidy2000/math/blob/83e8ea6cd43f5b51d1742c5c8937a79b180cb039/research/erdos-367-935-exact-prime-seam-and-density-bound.md). CRT makes the Z_p independent. For p≤k/2 there are always at least two multiples and Z_p counts valuation-one sites, so E Z_p=k(1/p−1/p²). For k/2<p<k there are two multiples with probability k/p−1 and otherwise the seam is zero. Conditional on two multiples, their quotient addresses are consecutive and their expected number not divisible by p is 2(1−1/p). Therefore
```
E L_k = k Σ_(p≤k/2) (1/p−1/p²)log p
          + 2 Σ_(k/2<p<k) (k/p−1)(1−1/p)log p.
```
Use the classical weighted PNT identity Σ_(p≤x) (log p)/p = log x−γ−Σ_p (log p)/(p(p−1))+o(1), obtained from Σ_(j≤x) Λ(j)/j=log x−γ+o(1) by removing higher powers. The first sum gives k log(k/2)−(γ+c)k+o(k). The second gives 2k(log 2−1/2)+o(k) by the PNT and partial summation; the factor 1/p in its correction costs only O(1). This proves the mean. Boundary choices at p=k/2 do not affect the limit.

## Exact variance constant via a bounded triangular array

Each Z_p takes values in an interval of width at most two. For p≤k/2 it is the number of multiples of p minus the number of multiples of p²; each of those counters changes by at most one with the start. For the larger primes the claim is immediate. Primes up to εk contribute O(ε k log k) in total variance by Chebyshev's bound for Σlog p. For p≥εk, the probability of any multiple of p² in the block is O_ε(1/k); replacing the valuation-one read by the corresponding plain multiple read changes its variance by that amount. If t=p/k<1/2, the resulting variance is {1/t}(1−{1/t}); for t>1/2 it is 4(1/t−1)(2−1/t). The PNT gives a Riemann integral after dividing the weighted sum by k log k. Letting ε→0, its value is
```
V = ∫_0^(1/2) {1/t}(1−{1/t}) dt
    + 4∫_(1/2)^1 (1/t−1)(2−1/t) dt
  = 9 log 2 − 4 − log(2π).
```
Indeed the first integral is Σ_(j≥2)[(2j+1)log((j+1)/j)−2]. Including j=1 makes the partial sum (2J+1)log(J+1)−2 log(J!)−2J, tending to 2−log(2π) by Stirling. The second integral is 12 log 2−8. Thus V≈0.40045. The largest centered prime read has size O(log k)=o(sqrt(k log k)), so Lindeberg's condition holds for the independent array and gives the Gaussian limit.

The period ∏_(p<k)p² has logarithm (2+o(1))k. A length-N empirical window differs in total variation from full CRT by O(period/N), which tends to zero in the stated range. The Gaussian assertion uses the same CRT normalization, so no transfer of unbounded moments is needed. Also directly, |L_k|=O(k log k); at the stated epsilon margin that total variation error is small enough even to transfer both moments at their indicated asymptotic scales.

The [marked residue law](https://github.com/eliottcassidy2000/math/blob/836991d4c5e21e1fd74636841a68ac0841beb786/research/erdos-powerful-block-growing-marked-residue-law.md) distinguishes a sampled bank from a worst-case address; the [finite-depth dyadic extremum](https://github.com/eliottcassidy2000/math/blob/1769331fa80b73ac158f2a9122cc263fbc9587e7/research/markoff-dyadic-finite-depth-maximizers-resonance-deficit.md) warns that an extremal class does not predict the typical density; the [first-hit Collatz ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests retaining the change when the second occurrence first becomes available. The new constant is a precisely calculated cost of sampling the seam rather than optimizing it.
