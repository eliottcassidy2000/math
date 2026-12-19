# A mixed-radix projective frame minimizes all pair valuation tails

Use [Euler's marked rank-two tree](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md): primitive columns over ℤ_p share the first projective digit in p+1 ways, then each deeper digit has p possibilities. This yields an explicit frame minimizing **every determinant-valuation tail simultaneously**, not just the largest valuation or the number of bad pairs at the first prime level.

At level k≥1 let L_k=(p+1)p^(k−1), write N=q_k L_k+r_k, 0≤r_k<L_k, and let A_k count labelled pairs sharing that level. Then every N-column frame has
```
A_k ≥ L_k binom(q_k,2)+r_k q_k.
```
Assign column names 0,...,N−1 by their successive remainders mod L_k. These remainders refine compatibly because L_k divides L_(k+1): the first digit uses modulus p+1, and each additional digit uses radix p. At every level all L_k boxes have occupancy q_k or q_k+1. The capacity argument is exact: if two boxes differ by at least two, shifting one label from the larger to the smaller decreases the pair count, which is the sum of binom(box occupancy,2). Thus the lower bound is achieved simultaneously at all k. Euler's projective chart lifts the assignment to primitive columns; for N≥2 their first digits already generate ℤ_p².

In particular the minimizing pair multiset is certified by a one-dimensional Ferrers table: a pair i,j survives level k just when L_k divides i−j. This one frame minimizes every sum of a nondecreasing function of the determinant valuations whenever the sum is finite (write the function as its nonnegative successive differences times the tail counts). It minimizes the maximum valuation as well. The minimum untruncated total valuation is the finite sum of the displayed A_k, ending at L_k<N. These minimal profiles can be attained simultaneously at finitely many prescribed primes by [the existing marked CRT construction](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md), without a claim for unmarked primes.

## The explicit second term

For fixed p and N→∞, the minimum total pair valuation is
```
[p/(2(p²−1))] N² − (N/2) log_p N + O_p(N).
```
To see this, write each summand at L=L_k as (N²/L−N+r(1−r/L))/2. The sum of 1/L over all positive levels is p/(p²−1); cutting it off at L<N leaves an O_p(1/N) tail. The count of retained levels is log_p N+O_p(1); Σ L over the retained levels is O_p(N) by geometric growth, bounding the remainder term. This is an exact all-threshold charged frame and an asymptotic for the sum, not an identification of different locations or a global height inequality.

The [Ferrers and Fibonacci guarded-address discussion](./chord-disk-catalan-loss-and-exact-collatz-descent.md) also distinguishes a whole staircase from a single boundary count: here successive occupancy balances are compatible because the capacities divide. The [calibrated reference problem](./tournament-clock-calibrated-noise-extra-references.md) has a similar distinction between simultaneous interval spacing and an isolated optimal gap. The [noncyclic marked cover theorem](./absolute-shtuka-marked-atom-noncyclic-cover-degree.md) concerns the different question of synchronizing individual ideal classes rather than spreading projective residue labels.
