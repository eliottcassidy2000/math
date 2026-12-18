# Heavy prime cylinders give maximal upper slope spikes at almost every totient-law point

This uses the [finite core](https://github.com/eliottcassidy2000/math/blob/05031dc561dcc697871ef17f16443c410f915e6f/research/erdos50-prime-core-sharp-tail-cutoff.md) in the opposite direction: seek an unusually heavy marked cylinder, not a uniform tail estimate. For the Schoenberg model write X=Σ B_p log(p/(p−1)), with independent P(B_p=1)=1/p, and let ν be its law. The model is classical (see [Kowalski's treatment](https://people.math.ethz.ch/~kowalski/probabilistic-number-theory.pdf)). The calculation below gives a full-ν-measure set with explicit finite core witnesses. It does not exclude a finite positive derivative on the exceptional set.

**Claim.** For ν-almost every x, along a sequence of radii r tending to zero,
```
ν([x−r,x+r]) ≥ r^o(1),
```
meaning that the lower local dimension is zero. More precisely the logarithmic upper exponent of the centered difference quotient is 1, its largest possible value. Almost every output exp(−X) is also Liouville. These metric conclusions do not assert that the support itself has dimension zero: the support is an interval.

**Proof by independent empty blocks.** Set L_n=√(n!) and Y_n=exp(L_n). Use increasing n large enough to avoid trivial initial blocks. The chance of no selected prime in (Y_(n−1),Y_n] is asymptotic to L_(n−1)/L_n=1/√n, by Mertens' product. The blocks are disjoint, so almost every realization has infinitely many such empty blocks.

Write W(Y)=Σ_{p≤Y} B_p log p. Its exponential moment at scale L=log Y is uniformly bounded:
```
log E exp(W(Y)/L) ≤ Σ_{p≤Y} (exp(log p/L)−1)/p
                 ≤ (e−1)/L · Σ_{p≤Y} (log p)/p = O(1).
```
Use Markov at 3 log n and Borel–Cantelli to get W(Y_n)≤3 L_n log n eventually. On each sufficiently late empty block, W(Y_n)=W(Y_(n−1))=O(L_n log n/√n)=o(L_n).

Independently of the heavy cylinder argument, E T_(Y_n)=O(1/(Y_n L_n)), by the prime counting upper bound. Markov and summability of 1/L_n give T_(Y_n)≤1/Y_n eventually almost surely. For a realized x, keep its particular cylinder at Y_n and let a be its finite log core. Then x∈[a,a+1/Y_n]. A new sample in the same cylinder has independent probability 1−O(1/L_n) of lying in that interval too. The cylinder probability is at least
```
(∏_{p≤Y_n}(1−1/p)) exp(−W(Y_n)) ≫ L_n^(−1) exp(−W(Y_n)).
```
So the centered radius 1/Y_n at x has the asserted heavy mass. For the Liouville assertion, exp(−a) has rational denominator at most exp W(Y_n). Its error is at most exp(−L_n) with L_n/W(Y_n)→∞ along the empty blocks. The rational approximants are distinct infinitely often: infinitely many B_p=1 by the independent divergence test, and the finite products strictly decrease at each new selection. Hence the limit is irrational and admits every approximation exponent. (A rational could not have these strictly different superpolynomial approximants.)

**Consequence and exact remaining gap.** At each finite log core a one can do even better: at all small r its right interval [a,a+r] has mass ≫_a 1/log(1/r), by fixing its finite prime set, excluding all additional primes up to 1/r, and using the same tail estimate. Finite log cores are dense, since the summands tend to zero and their unweighted sum diverges. Standard continuity and Baire category therefore give a dense Gδ set of points with arbitrarily large centered difference quotients: for each k take the open union over r<1/k with ν([x−r,x+r])>kr. The full-measure calculation above uses more than the Baire argument, and neither excludes all exceptional addresses in [Erdős 50](https://www.erdosproblems.com/50).
