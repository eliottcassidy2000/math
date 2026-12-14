# The first mixed-prime collision is rigid up to twice its degree

The [first-collision rigidity interval](https://github.com/eliottcassidy2000/math/blob/a5c54c63a607333bc051743140b2511f9bd7bfc0/research/mixed_prime_first_collision_window_exact_bayes_20261214.md) extends from H≤d<H+P to **H≤d<2H**, where H=2^(t−1)P and P is the product of the t distinct sheet primes. At d=2H there are exactly two new discrepancy types: double the multiplicities of the first checkerboard, or double all its cycle lengths. The original checkerboard with common padding is still allowed. All statements are up to interchanging the inputs and recovering the base cycle types, not a finer conjugacy class.

The improvement keeps both divisibilities of a site mass: w_j=j(m_j−m'_j) is divisible by j **and** by P. Dropping the first one hides the actual rigidity interval.

## A high prime coordinate already costs another full trade

For j=b product p_i^(e_i), with b prime to P, any nonzero entry has magnitude divisible by
```
lcm(P,j)=b P product_i p_i^max(e_i−1,0).
```
Each b-box has zero sum on every coordinate line. A nonzero b-box therefore has at least 2^t entries and positive mass at least bH. In particular no b≥2 can occur below 2H.

If a slice at e_i=e≥2 is nonzero, it has zero line sums along all other axes and at least 2^(t−1) nonzero entries. Its **absolute** mass is at least b p_i^(e−1)H. By cancellation along the i-lines, all the other slices together have absolute mass at least that much. Thus the positive discrepancy already costs b p_i^(e−1)H≥2H. Below 2H only the ordinary divisor cube b=1 and e_i in {0,1} remains. The line equations force one alternating constant, a nonzero multiple of P, so below 2H it is exactly the first checkerboard with arbitrary identical padding.

## Classify the new trades at 2H

If b≥2 occurs, its lower bound forces b=2 with all weights 2P in magnitude. Divisibility then confines the indices to 2 times the divisor cube. This requires 2 not in the sheet set and is exactly doubling all the lengths. With only the original cube and no high coordinate, amplitude 2P is exactly doubling the multiplicities; amplitude P corresponds to the older checkerboard with padding.

The sole remaining case is b=1 and a high exponent: equality requires the high axis be the prime 2, its high level be e=2, and its slice be a binary (t−1)-cube with entries of magnitude 2P. The odd prime axes must stay at levels 0,1 by divisibility. The other slices must cancel each entry of the high slice without any excess: they use exactly the same footprint, only its low 2-levels 0 or 1, and have the opposite signs at every occupied site. Each low slice is itself alternating on the footprint, so, up to global sign, the coefficients along the 2-axis are one of
```
(−2P,0,2P),       (−P,−P,2P),       (0,−2P,2P).
```
The first two are *not* legal collisions, despite having all line sums zero. Use the [actual return-count bounds](https://github.com/eliottcassidy2000/math/blob/89b88ba7fb97cf8133405332694951ca54a72cfc/research/mixed_prime_hall_fpt_fault_decoder_exact_overlap_affinity_20261214.md) on a 2-chain a,2a,4a in the footprint. There is no common padding at this discrepancy mass. In the first case the difference D of the two winding counts at 2a is −P/a although neither side has a cycle there. In the second case D at 2a is also −P/a but the side with more such cycles has only P/(2a), again impossible. The third case is the adjacent cube shifted once on the 2-axis, i.e. doubling all the lengths. Both new legal cases are realizable by the original pair-each-chain construction after doubling counts or lengths.

Therefore the cheap zero-line projections give almost the whole second-threshold classification, but the actual winding budgets remove two spurious endpoint candidates. This is a deterministic degree-histogram statement; it neither assumes nor proves an average law for padded collisions.
