# Bounded displacement without a periodic chart: A203069 and additive seams

## The bounded offset sequence of A203069 is not eventually periodic

Take the [A203069 greedy rule](https://oeis.org/A203069): append the smallest unused positive integer whose sum with the last term is odd and composite. Use the supplied permutation and displacement results as context. There is an elementary additional restriction: the offset a(n)−n is not eventually periodic. In particular no fixed residue clock plus an autonomous finite-state controller generates the actual offsets, even though the used/unused frontier stays bounded.

Suppose the offsets were eventually periodic, with even period P after enlarging the period if necessary. Let K bound their absolute values. At transition n, all numbers at most n−K−1 have already occurred, and all candidates between there and the selected a(n) live at offsets in a fixed finite window. For sufficiently late n, the used/unused status at each such offset depends only on n modulo P: the position of a value in that window is itself within K of the value, so test the finitely many preceding positions in the periodic tail. The parity condition is also phase dependent.

If there is any late same-parity-as-a(n) unused candidate b(n)=n+c smaller than a(n), that same rejected candidate exists for the entire phase. Its sum with a(n−1) is an odd affine progression of step 2P. Greediness says every sufficiently late member is prime. That cannot happen: take one member s>1 and advance by a positive multiple of s steps, producing a larger multiple of s. Thus eventually there are no such rejected candidates. Each parity subsequence then consumes the least remaining member of its own parity class in order. Any finite initial missing labels get used, and the parity counts of positions and consumed integers agree, so eventually a(n)=n. The sums would then be 2n−1 for all large n, contradicting infinitely many odd primes.

The fixed-modulus impossibility is not an impossibility of a bounded-memory proof that reads the true composite tests. It is the difference between a finite window and a periodic quotient of its input.

## The exact finite analogue: no improvement close to a pullback

In the additive-address seam, a row i∈F₂^e stores a covector l_i and edge ij is bad when (l_i+l_j)(i+j)=0. Use the three-bit pullback, whose bad pairs are exactly the pairs inside each of eight equal fibers, each of size r=q/8, q=2^e. Define displacement here as the number t of row covectors changed, not an arbitrary relabeling of the vertices. The baseline error is q(r−1)/2.

Let t_a count changed rows in fiber a. Any changed row adds a nonzero covector d_i. Acting alone it flips exactly q/2 comparisons, with at most r/2 from its own bad fiber: a linear bit on the fiber's direction space is either zero or balanced. Its solo error increase is therefore at least q/2−r=3q/8.

To run all these changes at once, the only correction to adding the solo costs is a pair changed at both ends. If both endpoint bits flip, the net flip cancels: this costs two less than the solo sum on an originally good pair, and two more on an originally bad pair. Ignoring the favorable bad-pair correction and allowing every originally good pair of changed rows to cancel gives the rigorous exchange bound
```
M−M₀ ≥ t(3q/8+1−t) + 2 Σ_a binom(t_a,2).
```
For q=64, this is strictly positive for all 1≤t≤27. For t≤24 the first term is already positive. For t=25,26,27 the minimum fiber cost occurs at an even distribution of occupied rows across the eight fibers, and the right side is respectively 54,34,12. Thus **any assignment beating 224 must differ in at least 28 row covectors from every three-bit pullback**, even after taking the best comparison-invisible adjustment (common covector and alternating bilinear form). The same statement holds for any other assignment attaining the pullback mask, since the solo and pair ledger uses only that mask.

This supplies an exact radius to a near-optimal search. For example a candidate may not be described as repairing at most 27 rows of *any* compressed chart, not just a chosen chart. It does not yet improve the unrestricted [216–224 numerical bracket](additive_seam_rigid_hyperplane_cross_cost.md). In the sequence, bounded displacement does not mean the arithmetic tests can be replaced by periodic state; in the seam, any genuine improvement must leave a large row neighborhood of every periodic three-bit quotient. The analogy is a constraint on what compression may discard, not a reduction between the problems.
