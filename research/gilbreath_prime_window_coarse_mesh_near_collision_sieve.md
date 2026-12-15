# A coarse threshold mesh works on genuine Gilbreath prime windows

The [exact-tie sieve](https://github.com/eliottcassidy2000/math/blob/b29ae4fde6400d76abb4b8c89503f5936b6fe7a9/research/gilbreath_accidental_prime_window_ties_zero_density.md) admits a finite-resolution version. Fix a fold depth D and 0<β<1. Put L=log X and T=L^β. On a positive proportion of consecutive-prime windows starting in [X,2X], the [dyadic-labeled thresholds](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) have full named rank using one common mesh of spacing T per channel, on windows of
```
H = floor(c_D (L/(T+1))^(1/(4D+7)))
```
consecutive gaps. The same mesh works on each of these windows after arbitrary perturbations of its marked prime positions by at most T/2^(D+3). This is an unconditional finite-resolution statement about the tape, not a prime-gap distribution.

## The slab average: one factor T+1, not a larger singular-series penalty

Let the chosen anchor have offset h₀=0 and take r other distinct offsets in [0,Y]. Fix a nonzero integral linear functional A(h) and impose |A(h)|≤T. For each pair difference d=h_i−h_j, consider the number of eligible tuples with a specified nonzero d.

* If d and A are independent linear forms, first choose the value of A in O(T+1) ways, then fix r−2 free coordinates. Each d has O((T+1)Y^(r−2)) occurrences and |d|≤Y.
* If they are proportional, each fixed d leaves O(Y^(r−1)) possibilities but |d|≤C_A T. This case also covers r=1.

In both cases,
```
sum_(eligible h) (|d|/φ(|d|))^M  ≪_(M,A,r)  (T+1)Y^(r−1)
```
for each fixed M. Indeed the mean of (n/φ(n))^M is bounded, by expansion over squarefree divisors as in the exact-tie proof. In the independent case sum over all |d|≤Y; in the proportional case sum only to C_A T. The local singular-series factor is at most one away from primes dividing pair differences, and at most (1−1/p)^(-r) otherwise. Hölder over the labeled pair differences and the [fixed-tuple Selberg upper bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) give at most
```
O( (T+1)Y^(r−1) [X/(log X)^(r+1)+1] )
```
slab witnesses in a polylogarithmic box. In particular, unlike a slice-by-slice argument with pointwise singular-series bounds, the proportional case incurs no extra loglog factor.

## Transfer to a single mesh

Use as the finite family of coefficient words all possible signed fold comparisons, zero-gap and zero-distance tests, and sums/differences of two named distances, keeping only nonzero formal words. Their active support has size at most 4(D+2) prime labels. After retaining the block start as an anchor there are at most r=4(D+2) further offsets. Restrict spans to Y=C H L; only O(1/C) of starting primes are lost by the mean-span estimate. For each nonzero word exclude the slab of width 4T. The relative sieve loss is O_D((T+1)(C H)^(4D+7)/L)+o(1), small for large fixed C followed by small c_D. The good fraction is positive in every sufficiently large dyadic interval.

On a good tape every fold comparison stays strict. Within the fixed sign chamber, each comparison of distance forms has coefficient 1-norm at most 2^(D+3) in the prime coordinates. Under the stated perturbations, it moves by at most T; initial gap ordering and cell signs remain unchanged by induction. Distinct named edges within one dyadic channel cannot be structurally equal, so their distances are separated by more than 3T even after perturbation. A common mesh at the nonnegative multiples of T up to Y+2T therefore crosses each edge in a separate step within its channel. Structural equalities across channels are not claimed to disappear.

For a fixed window and a particular r+1-prime stencil, omitting the artificial block anchor and balancing the Markov and sieve bounds yields an exceptional fraction O(((T+1)/L)^(1/r)), as long as T+1≤L. Neither this nor the growing-width construction gives uniform depth, marked prime-panel vetoes, or a route through the wall starting at 2. The [small total-variation sieve](https://github.com/eliottcassidy2000/math/blob/9e45b959e2f2469178bb063cdd274e21f55de27e/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md) is a different regime: it controls many simultaneous small differences, whereas this controls individual near-collisions over all labels of one sweep.
