# A positive unit-residue run forces long jumps in both parities

The [positive mod-105 census](https://github.com/eliottcassidy2000/math/blob/71dce65819e1da9079010a2dc362785f879c385a/research/gilbreath-four-address-span-spectrum-and-positive-mod105-through-billion.md) counts actual primes but also gives a general necessary gap-density bound. The underlying half-gap constraint is stronger: it is a two-path packing constraint, not a count of isolated large differences.

Write G_0,…,G_L for positive half-gaps, B_i=|G_(i+1)−G_i|, i=0,…,L−1. Assume all B_i have one common nonzero residue r mod Q, and each consecutive pair of B entries is unequal. Then
```
|G_(i+2)−G_i| ≥ |B_(i+1)−B_i| ≥ Q       (0≤i≤L−2).
```
The first inequality is reverse triangle inequality with center G_(i+1); the second uses the common residue and positivity of the resulting folded cell. Thus on **each parity path** of G indices, every consecutive edge uses a half-gap at least Q+1, and the pair of half-gaps sums to at least Q+2.

Let n=L+1 and M=⌊ceil(n/2)/2⌋+⌊floor(n/2)/2⌋. Take alternating disjoint edges on both parity paths. They witness at least M distinct half-gaps ≥Q+1; in particular the requisite fraction tends to one half, rather than one quarter. The full physical span of the supporting consecutive-prime block is at least 2(n+QM), since unpaired half-gaps are at least one. This bound applies to an individual interval, without a prime distribution assumption.

For a compatible upper scale take the least positive representative r, and repeat the four half-gaps (1,1+r,1+Q+2r,1+Q+r). Their successive B values, including across the period boundary, alternate r and Q+r. This has mean half-gap 1+Q/2+r. Thus for fixed small r, no bound using only these half-gap conditions can improve the leading coefficient of Q in the long-run span (the lower mean is 1+Q/2). The example here is an integer tape; it does not assert admissibility at every prime or prime occurrence. In particular neither the packing bound nor the example constrains the leading wall at prime 2.
