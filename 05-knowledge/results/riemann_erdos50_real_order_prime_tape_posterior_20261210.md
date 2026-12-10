# A real-order collision tilt has an explicit prime-tape posterior

December 10, 2026. The [all-real collision moments](riemann_erdos50_subquadratic_collision_moments_20261210.md) give the normalizing constant, while the [integer-copy posterior](riemann_erdos50_collision_consensus_posterior_20261210.md) describes agreement among copies. A single sample can be tilted by any real order q>1, including nonintegers, and still has a clean joint prime-address and late-clock limit.

Use the same marked law µ, with rational nonzero residue vectors, and prime tape giving W. Give the tape probability proportional to µ(B(W,h))^(q−1). Put L=log(1/h) and B=h^(-1)L^C for a fixed sufficiently large C depending on q. Under this tilt:

1. The **selected set up through B**, extended as an empty set above B, converges in total variation to a finite product address S with independent inclusion probabilities 1/[1+(p−1)^q].
2. The normalized local mass L µ(B(W,h)) converges jointly with the address to a_S=e^(−γ)∏_(p∈S)(p−1)^(-1), and W is within o(h) in probability of the finite address sum of the truncated tape.
3. The late tape beyond B, with time coordinate log log p−log L, converges to an independent rate-one Poisson process with uniform reduced-residue marks. The rate is **one**, not q: this is a tilt of one observed tape, not a difference process of q physical copies.

The distinct limit rates are a way to separate the collision tilt from the integer-copy disagreement experiment.

## Measure-level approximation

Fix Q and write g for the submeasure keeping a prefix through Q, no selected primes in (Q,B], and tail norm ≤h/3. Write b=µ−g. The [bin-norm estimate](riemann_erdos50_subquadratic_collision_moments_20261210.md#late-landing-mass-in-the-%E2%84%93q-norm) makes L||b||_(q,h) small as h↓0 and then Q→∞, while L||g||_(q,h) stays bounded. Its estimate of the discarded tape works at all q>1.

Compare the unnormalized tilted tape with the submeasure supported on the kept event and weighted by g(B(W,h))^(q−1). The latter is pointwise dominated by the former. Their total mass difference, multiplied by L^q, goes to zero in the two limits. For q≤2 this is the subadditivity and Hölder argument of the collision-moment proof. For q>2 use (a+b)^r−a^r≪_r a^(r−1)b+b^r for r=q−1, and apply generalized Hölder on h-cubes; the exponents of the mixed factors sum to q and at least one factor is the vanishing L||b||_(q,h). The discarded part of the center measure is treated in the same way. After normalization, this proves approximation in total variation between the actual tilt and the kept-event tilt, with error tending to zero after Q grows.

For fixed Q and h small, each kept cohort is isolated from all the others and fits in one radius-h ball about any of its points. Thus its tilt factor is constant, equal to its cohort mass to the power q−1. The relative cohort weights are precisely the q-th powers of the prefix odds, giving independent probabilities 1/[1+(p−1)^q] for p≤Q. Under the kept comparison, none of the primes from Q to B is selected, and the limiting product address has probability O(∑_(p>Q)p^(-q)) of any selection there or above. This proves the entire truncated-address total variation claim by taking Q large.

## Local mass and late clock

The kept cohort mass scaled by L tends to a_S as in the collision proof. Replacing g(B(W,h)) by µ(B(W,h)) changes this local observable by o(1) in probability under the tilt, in the same two-limit sense: under the kept tilt the density factor is at most O(L^(-(q−1))) before normalization. Apply the mixed bin bound to ∫ b(B(W,h))^(q−1) dg(W) and use Markov at threshold ε/L. The mass error thus vanishes with the discarded norm. The tail beyond B has expected norm O(1/B)=o(h), even after imposing that it be ≤h/3, whose probability tends to one. Consequently the geometric approximation by the truncated address also holds under the actual tilt.

Under the kept tilt, primes beyond B have exactly the original independent law subject only to the tail-norm event, of probability 1−o(1); they are independent of the prefix. The prime reciprocal sum on an interval in log-log time converges to its length, with uniform partition among the fixed reduced residue classes, while the sum of squared individual probabilities goes to zero. This is the ordinary marked Poisson limit, with its left time boundary at o(1). Combining it with the measure-level approximation proves independence from the limiting address and the local-mass observable.

This extends the size-biased local-mass description to a complete observable-and-address posterior at every real tilt q>1. It is not a limit at q=1, where the product address would no longer have finite support.
