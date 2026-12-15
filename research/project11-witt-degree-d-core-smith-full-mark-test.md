# Degree-d Witt stability: full marks force blocks of d Smith delays

Extend the [paired quadratic Smith law](https://github.com/eliottcassidy2000/math/blob/3b0b3a54b388d0a0e4ca8aad4806199eee4b6526/research/project11-witt-quadratic-core-paired-smith-and-lift-delays.md). Let R be an unramified Witt DVR and S/R the unramified extension of degree d≥2. Choose θ∈S generating the residue extension. Let M be finite free over S and B an R-direct summand of M. Define the **full** comparison map
```
T:B → (M/B)^(d−1),   b ↦ (θb,…,θ^(d−1)b) mod B.
```
Then each positive finite Smith exponent, and also the infinite exponent, has multiplicity divisible by d. This is not asserted for testing one power when d>2.

**Proof.** For every m≥1, the kernel mod p^m consists of x for which every θ^j x, 0≤j<d, is in B_m. It is stable under θ because the monic degree-d relation closes the last power. Hence this kernel is an S/p^m-module. Its cyclic-factor lengths over R/p^m come in groups of d. In Smith coordinates the lengths are min(m,ν_i); taking the number of lengths at least m for every m, then taking differences, proves the stated divisibility. A finite exponent ν stops contributing to the projected kernel at any fixed depth after ν further digits, by the same Smith-coordinate calculation as in the quadratic case.

**Explicit local blocks.** Unit channels are made from B=R e in S e. Infinite d-tuples come from B=S e. For an arbitrary finite exponent ν>0 take two S-axes e,f and the rank-d graph
```
B={xe+p^ν ℓ(x)f : x∈S},
```
with ℓ:S→R a linear functional nonzero mod p, for example projection onto the first coordinate in the power basis. This graph is a direct summand over R. In its quotient, the comparison on x is p^ν times (θ^j ℓ(x)−ℓ(θ^j x)) for j=1,…,d−1. The divided map is injective mod p: a nonzero x in its kernel would have ℓ(ax)=aℓ(x) for every residue scalar a; since the left side lies in the base field, ℓ(x) would have to vanish, forcing ℓ to vanish on the entire field. Thus all d exponents are exactly ν. Disjoint blocks realize every prescribed grouped profile with enough independent S-axes. The construction keeps the same lift throughout. It is not an integral section across primes.

There is a parallel caution in the [Gilbreath high-bit example](https://github.com/eliottcassidy2000/math/blob/6f6e8b775abf044d77be76dec32a20dc6304b9c6/research/gilbreath-cap-two-many-history-identical-screen-family.md): a single marked read can be enough for one output but not for the closed orbit of reads. For the present theorem the closure is supplied by every power before testing stability; omitting a power is not innocuous. Neither example supplies the infinite prime-wall height estimate.
