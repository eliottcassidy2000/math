# A sharp-order obstruction to uniform fixed-histogram CRT mixing

The [carry-code upper bound](https://github.com/eliottcassidy2000/math/blob/46865d6e35b5c6b3542110a16eceabe1ced61f44/research/riemann-hardy-littlewood-histogram-crt-larger-moduli-by-carry-codes.md) gives pointwise relative mixing through moduli exp(c k/log k) for a fixed typical histogram on k digits, with a fixed carry suffix. The order of that scale cannot be increased uniformly, **even without any prime weight and even in base 2**. The obstruction is an entire orbit of equal Fourier coefficients, not just one slow character.

The sharp order was obtained independently in the [general-radix resonant family](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md). This binary calculation gives an explicit decay constant, a fixed-power total-variation obstruction, and the finite census permutation check.

## Exact statement and proof

Put m=2^L−1, k=RL, and choose uniformly from length-k binary words with exactly floor(k/3) ones. Leading zeros in the variable block are allowed; a fixed leading 1 can be prepended. Write N for the value. Any fixed lower suffix that absorbs a subsequent +2 can likewise be appended: prepending and appending act by an invertible affine map modulo odd m, so they do not change the maximal relative discrepancy.

Let A=E exp(2πiN/m). For every fixed R, as L→∞ its modulus tends to ρ^R, where
```
ρ = |Π_(j≥1) (2/3 + (1/3) exp(2πi·2^(−j)))|
  = 0.2264656504...
```
The product converges to a nonzero value: no factor vanishes, and the differences from 1 are absolutely summable. More quantitatively, uniformly for 1≤R=O(log L),
```
|A| = ρ^R + O(log³(L)/L).
```
Indeed, in each of the R blocks, keep only the J=ceil(4 log_2 L) highest positions (for sufficiently large L). Their coefficients modulo 1 are 2^(−j)/(1−2^(−L)), 1≤j≤J. Dropping everything else and replacing the denominator by 1 changes the character expectation by O(R 2^(−J)+R 2^(−L)). The RJ retained bits are draws from the fixed population without replacement. Couple to sampling positions with replacement, at cost at most binom(RJ,2)/k, the probability of a repeated position. Those independent bits have success probability floor(k/3)/k; changing it to 1/3 costs at most RJ/k. Independence now gives the truncated product to the R-th power, and restoring the missing factors costs O(R 2^(−J)). The sum of errors is O(log³(L)/L).

The law modulo m is invariant under N↦2N: cyclically rotate all k positions, using 2^k=1 mod m. The L frequencies 2^j (0≤j<L) are distinct modulo m. They all have Fourier coefficient A. Let E(x)=m Pr(N=x)−1. Parseval, with normalized counting measure on residues, gives
```
max_x |E(x)| ≥ (m^(−1) Σ_x |E(x)|²)^(1/2) ≥ sqrt(L) |A|.
```
Consequently for R=floor(α log L), every fixed 0<α<1/(2 log(1/ρ)) gives maximal relative discrepancy at least (1−o(1)) L^(1/2−α log(1/ρ)), which tends to infinity. Yet log m ~ (log 2)/α · k/log k. At power-sized m≈2^(k/R) for fixed R, even total variation from uniform stays at least (ρ^R−o(1))/2, by just one character. The claim is about relative accuracy for individual residue classes and about a fixed histogram, not a denial of averaging over histograms or over moduli. Numerical replay values for L=960 at R=1,2,4 were 0.2264250, 0.0510765, 0.00259893 for |A|, respectively. They can be reproduced by the recurrence A(t,s)=(1−s/t)A(t−1,s)+(s/t)exp(2πi·2^((t−1) mod L)/m)A(t−1,s−1), with A(0,0)=1 and infeasible cases omitted.

## The fifteen tallies as a marked experiment

Use positive Armstrong counts by base, not the Armstrong fixed points themselves. The [original census](https://deimel.org/rec_math/dik2.htm), [positive base-15 list](https://oeis.org/A161952), and [earlier factorization and Gaussian two-digit analysis](https://github.com/eliottcassidy2000/math/blob/02ffd19c63e56ab3d696bd538984723cb65483e1/research/narcissistic-base-counts-gaussian-fibers-and-prime-readout.md) give the inputs, with the correction 203→202 at base 15 (203 includes zero). We permute the digits of each census total in its own base, drop leading-zero arrangements, and test each resulting integer n and n+2 by trial division.

| Base | Positive tally | Digits | Distinct values | Twin starts |
| --: | --: | :-- | :-- | :-- |
| 2 | 1 | 1 | 1 | – |
| 3 | 5 | 1,2 | 5,7 | 5 |
| 4 | 11 | 2,3 | 11,14 | 11 |
| 5 | 17 | 3,2 | 13,17 | 17 |
| 6 | 30 | 5,0 | 30 | – |
| 7 | 59 | 1,1,3 | 59,71,155 | 59,71 |
| 8 | 62 | 7,6 | 55,62 | – |
| 9 | 58 | 6,4 | 42,58 | – |
| 10 | 88 | 8,8 | 88 | – |
| 11 | 134 | 1,1,2 | 134,144,254 | – |
| 12 | 87 | 7,3 | 43,87 | – |
| 13 | 201 | 1,2,6 | 201,249,357,417,1029,1041 | – |
| 14 | 103 | 7,5 | 77,103 | – |
| 15 | 202 | 13,7 | 118,202 | – |
| 16 | 293 | 1,2,5 | 293,338,533,593,1298,1313 | – |

There are five successful base-marked permutations in 37 tested, including four starting at the count itself. These are tiny exact orbits, not a statistic of the primes in long digit fibers. For comparison, using the supplied base-15 spelling of 203 gives permutations 203 and 133, both divisible by 7; positive 202 instead forces evenness in both permutations. The base-7 count 59 is the unique orbit here with two successful permutations. It illustrates the distinction between an invariant digit sum and information carried by digit order.

## What this changes in the triangle-deficit route

The [two-mark small-CRT mass bound](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md) says even perfect actual-prime estimates at subpower moduli miss almost all of that positive valuation pool. The present obstruction complements it: the full fixed-histogram integer model cannot simply be promoted to uniform pointwise estimates at power-sized moduli. The witness moduli here are arbitrary odd moduli, not necessarily the product of two distinct prime powers in the actual test. A weighted average over the named radix products, a less restrictive conditioning, or a signed pooling rule remains a different question. No Hardy–Littlewood asymptotic follows. The [primary Mauduit–Rivat theorem](https://annals.math.princeton.edu/2010/171-3/p04) concerns the digit sum on single primes, not this two-prime weighted average.

The useful transfer from the [Gilbreath Mersenne hidden-address model](https://github.com/eliottcassidy2000/math/blob/8995dd69c3f3326925ceb7fcc0c404323dfd23ff/research/gilbreath-homometric-word-pairs-hide-independent-mersenne-gap-bits.md) is structural, not statistical: an exact cyclic radix relation leaves a named register even after a marginal is fixed. In Gilbreath the retained register is a marked Pascal output bit, while here it is a whole Fourier orbit. The synthetic obstruction supplies no bound on actual prime-index lags. The [digit-circle and twin-window atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e1a3d1767ca2eb799149e38a2a4fb19175d5c3f4/abstract-concepts/narcissistic-digit-circles-and-trimmed-twin-window.md) is the parallel reminder to check which marks survive before pooling.
