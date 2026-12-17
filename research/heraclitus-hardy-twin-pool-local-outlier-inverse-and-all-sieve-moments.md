# A local inverse for missing short-block twin reports, with all fixed sieve moments

The [sharp second-moment stability theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e1472abb962d2717113e4a182fc23070f1a36c99/abstract-concepts/hardy-littlewood-density-one-pool-sharp-outlier-stability.md) gives average count error O(ε+√δ) if a δ-fraction of pooled block reports is missing and the normalized counts have bounded second moment. The same dynamical comparison actually localizes each omitted report exponentially. And at prime-block lengths of order at least log² X, the upper-bound sieve gives *every fixed moment*, improving the exceptional exponent to 1−1/r for any fixed r>1.

## Deterministic pointwise envelope

Use cyclic indices, real values x_i≥0, and q_i=x_i(x_(i+1)+x_(i+2)). Let E be the arbitrary bad report set. Outside E assume |q_i−2|≤1/20. Set T={j : one of j,j+1,j+2,j+3 is in E}, and define
```
d_j = 1(j∉E) |log(q_j/2)|,   z_j = 1(j∈T)(1+x_j).
```
There are absolute C<∞ and 0<ρ<1 such that, with cyclic extension to integer indices,
```
|x_i−1| ≤ C Σ_(k≥0) ρ^k [d_(i+k)+z_(i+k)].
```
This gives a local certificate and in particular bounds any fixed ℓ^p norm, 1≤p≤∞, by the corresponding norms of d and z. It requires no assumption on the values of the bad reports themselves.

**Large and small values.** Write L_i=x_i 1(x_i≥8). The growth lemma in the cited proof gives x_(i+3)≥(3/2)x_i whenever x_i≥8 and i is not in T. Iterating until the first T is mandatory on a finite cycle. Thus L_i≤Σ_(k≥0)(2/3)^k z_(i+3k). If x_i<1/10 and report i is good, at least one of x_(i+1),x_(i+2) exceeds 8, since otherwise q_i<1.6. Thus the indicator of a small clipped coordinate is dominated by 1(i∈E)+(L_(i+1)+L_(i+2))/8.

**Log-clipped inverse.** Clip x_i to [1/10,8], call its log y_i, and use r_i=y_i+log((exp(y_(i+1))+exp(y_(i+2)))/2). On a good report with all its entries unchanged, |r_i|=d_i. In all other cases its bounded magnitude can be charged to 1_E and the high/small indicators for its three entries. The preceding estimates therefore dominate |r_i| by a one-sided exponential sum of d+z. As in the cited proof, the log-sum-exp coefficients a_i,1−a_i are bounded below by a fixed positive number, and substituting the next equation gives
```
y_i=(a_i a_(i+1)−1+a_i)y_(i+2)
       +a_i(1−a_(i+1))y_(i+3) +r_i−a_i r_(i+1).
```
The two absolute transport coefficients sum to at most θ<1. After l iterations, each reached position lies at offsets 2l,…,3l and the total coefficient weight is at most θ^l. At a fixed offset k the full resolvent coefficient is therefore at most a constant times θ^(k/3), up to an index shift from r_(i+1). One can do this on the lifted integer line with periodic data, so no wraparound counting issue arises. Convolving the two exponential bounds preserves exponential decay after slightly increasing the decay base. Finally the difference between x_i and its clipped value is at most L_i plus the low-value indicator, and exp on the clipped box has bounded derivative. This proves the pointwise statement.

With average x_i^r≤K_r, r>p≥1, the envelope yields
```
(average |x_i−1|^p)^(1/p) ≪ ε + (1+K_r^(1/r)) δ^(1/p−1/r)
```
when d_i≪ε and |E|/N=δ. This uses |T|≤4|E| and Hölder. A plateau perturbation needs the ε term. With r finite a single spike of height N^(1/r) keeps the mean r-th power bounded and spoils at most three reports; its discrepancy has exactly the order δ^(1/p−1/r). Thus the moment-dependent power is sharp for arbitrary nonnegative arrays.

## Why every fixed moment is available on prime blocks

Partition a dyadic interval [X,2X] into blocks of length H, with log² X≲H≤X/2. Let M_i count twin starts in block i. For each fixed integer r≥1,
```
average M_i^r ≪_r (H/log² X)^r.
```
It is enough to count factorial moments of each order j≤r. For j distinct starts in one block, anchor the first at m and write the others as m+h_s, 1≤h_s≤H. Positive offsets differing by two cannot both be twin starts above 3: the three consecutive translates by 2 would contain a multiple of 3. Thus the relevant marked tuple contains 2j distinct positions. Apply the standard [Selberg upper-bound sieve for prime tuples](https://www.ams.org/bookstore/pspdf/gsm-134-prev.pdf#page=20) over the anchored dyadic range, with shifts bounded by H+2, to bound the number of m by O_j(X times the tuple singular series divided by log^(2j) X). Nonadmissible tuples give no large-prime matches.

Here the sum of singular series over the offset box is O_j(H^(j−1)); this upper bound does not require any averaged prime conjecture. For primes dividing no nonzero difference between two marked positions the sufficiently large local factors are 1+O_j(p^−2). At other large primes a factor is at most 1+C_j/p, and all small primes are bounded by a constant depending on j. Hence the singular series is bounded by a constant times a product, over the finitely many nonconstant differences h_s−h_t+e with e∈{0,±2}, of
```
g(u) = product_(p | u)(1+C_j/p).
```
The constant within-pair differences ±2 cost only a fixed factor. Set g(0)=0 when forming an upper bound on the valid tuples after removal of the vanishing differences. Each nonconstant linear difference has coefficient 1 or −1 in at least one free offset, so one free summation controls its box mean. For any fixed power L, ∑_(1≤|u|≤Y) g(u)^L≪_(j,L)Y by the squarefree divisor expansion with weights O_(j,L)(1/p) and summing multiples of each divisor. Hölder across the finitely many differences gives the asserted box bound. Dividing by the number of blocks yields the factorial moment bound O_j((H/log² X)^j); the normalized ordinary moment follows since H/log² X is bounded below.

As a result, on the actual prime blocks the conditional density-one reduction loses only δ^(1−1/r) in mean for every fixed r. The constants may depend on r; this does not give a uniform linear-in-δ theorem. In addition the pointwise envelope distinguishes a nearby spoiled block from an equally large error many blocks ahead. The missing estimate is still the density of inaccurate pooled **four-prime** reports, not the moment bound or the deterministic recovery step.
