# Finite marked lifts do not survive the infinite logarithmic overlap

The [two-grade CRT witnesses](https://github.com/eliottcassidy2000/math/blob/2250edba73bb4ce21f5f534c4892a350470f8d7d/research/project03-marked-mixed-grade-overlap-crt-witnesses.md) and their [sharp finite heights](https://github.com/eliottcassidy2000/math/blob/c441e743fac95b89b926b87415efb4de5a84de89/research/project03-exact-height-two-grade-integral-witnesses.md) solve a finite-stage gluing problem. They cannot be made compatible at arbitrarily large depth with the same nonconstant leading mark.

Let U=log(1+T) and let A_N, B_N be the integral monomial and logarithmic lattices in Q[T]/(T^(N+1)). Write F=Σ a_i U^i with a_i∈Z and F∈A_N, and let j be its first nonconstant nonzero index. Then

    (∏_{j<p≤N−j+1, p prime} p) divides a_j.

Indeed take a prime p>j and compare the named coefficient of T^(j+p−1). In a product of i logarithm terms, a factor of T-degree divisible by p first becomes possible at total degree i+p−1. Thus all contributions from i>j are p-integral. In U^j there is exactly one pattern of factors with a p-denominator, with one degree p and j−1 degree-one factors. Its coefficient is j(−1)^(p−1)/p. All other terms are p-integral. Since p∤j, no other grade can absorb the denominator of a_j at this first exposure. This proof uses the original common T-coordinate; the Artin–Hasse coordinate gives the same result from the first q-step of the marked residue block.

Consequently Z[[T]] ∩ Z[[log(1+T)]]=Z inside Q[[T]]. The same proof works over Z[S^(−1)] for any finite set of primes S, omitting those primes from the product. In particular the inverse limit of the finite integral overlaps is exactly the constants: no nonzero leading index survives, however freely one corrects higher grades while preserving the leading coefficient.

There is also a quantitative height fence. Define H_1(N) to be the least coefficient sup norm in the marked U-frame for F∈A_N∩B_N with a_1≠0. The explicit bounds are

    ∏_{p≤N}p ≤ H_1(N) ≤ lcm(1,2,...,N).

The upper bound is the single marked term lcm(1,...,N)U. Both bounds have log equal to (1+o(1))N by the prime number theorem, so log H_1(N)=(1+o(1))N. The same lower rate holds at every fixed first grade j; a single term lcm(1,...,N)^j U^j supplies an upper rate jN+o(N). No asymptotic for the exact least height at j>1 is asserted.

A moving prime therefore sees a feature invisible to any fixed finite-prime experiment. This does not obstruct every candidate absolute shtuka. It obstructs the particular rule that a nonconstant object have **one** integral Taylor series simultaneously in these two literal coordinates at every depth. A candidate using these coordinates must specify which changes of frame, allowed denominators, or degree-dependent lattices replace that rule before claiming a compatible lift.
