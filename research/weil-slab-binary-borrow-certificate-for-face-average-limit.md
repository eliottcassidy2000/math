# A binary carry certifies when the dyadic face method cannot decide a slab

The [sharp missing-face cutoff](https://github.com/eliottcassidy2000/math/blob/91e7a96bcb84344debff64238b5a92d95667e5a0/research/hadamard-even-slab-sharp-dyadic-face-cutoff-boolean-gauges.md) and the [all-face purity sieve](https://github.com/eliottcassidy2000/math/blob/43cbf685822b7bbbbcb06f4b63ecc4d9aa11d26c/research/hardy-slab-pure-higher-sign-gauges-all-face-sieve.md) exclude a pure Boolean sign when the compatible face forces mean 1/2 for its integral indicator but all its permitted monomial means are 2-adic integers. On another rail, **every** face eligible for that test has a nonintegral moment.

**Theorem.** Suppose Q=2^k divides m+1 and d<Q. On the m-of-2m slab, fix any a coordinates in and b out with a+b<d. On the remaining face some single monomial of degree at most a+b+1 has a mean of strictly negative 2-adic valuation. In particular for a Mersenne half-weight m=2^k−1, no choice of this type gives the all-monomial 2-adic contradiction in any slice degree d≤m. For quintic m=7 or 15, trying more asymmetrical faces alone will not close the case by that method. This is a limitation of one test, not a Boolean-gauge construction.

## Direct certificate

Write c=a+b+1, so 1≤c≤d<Q. Free weight and dimension are K=m−a and N=2m−a−b. Denote binary digit sum by s. Legendre's factorial formula gives, for 0≤j≤K,
`v₂((K)_j/(N)_j)=s(K−j)−s(K)−s(N−j)+s(N)`.

For a+j<Q and c+j<2Q, the low k bits of K−j are the complement of a+j; the low k+1 bits of N−j are the complement of c+j. Higher contributions are fixed in each difference separately. Thus the valuation is exactly
`s(a) − s(a+j) − s(c) + s(c+j)`.
Choose j by the position of c below the next dyadic wall:

* If c is a power of two, take j=c. Then a<c and s(a+j)=s(a)+1, while s(c+j)=s(c)=1, giving valuation −1. It is the *first* failure on that face: for j<c the valuation reduces to s(a)+s(j)−s(a+j), which is nonnegative. Since c<Q, we have 2c≤Q and a+j<Q.
* Otherwise let P be the least power of two greater than c and take j=P−c. Then 1≤j<c, a+j<P, and c+j=P. Adding the two numbers a+j and c produces a+P. Each summand lies below P, and their sum reaches P, so at least one binary carry occurs. Consequently s(a+j)+s(c)>s(a+P)=s(a)+1, giving negative valuation. Here P≤Q ensures a+j<Q and c+j<2Q.

The witness has a+j<Q≤m+1, so j≤K and no monomial vanishes from exceeding the free weight. It uses at most c≤d free names.

## What is and is not being blocked

The [shifted-face spectral descent](https://github.com/eliottcassidy2000/math/blob/4f8e27da07e109df274a6887c67bb29e985aeb96/research/nemenyi-slabs-shifted-face-spectral-degree-cutoff.md) retains an eigenfunction rather than only separate moment integrality; the present countercertificate does not apply to that argument. It also does not rule out combining faces with cancellations or exploiting relations between the coefficients of a Boolean harmonic. The sharp witness is a letter-by-letter binary carry, like the [address-aware Gilbreath chamber](https://github.com/eliottcassidy2000/math/blob/ffb363dbab64a686527d582c8dc3cbdb640638a2/research/fermat-ferrers-carry-short-chamber-tail-and-quartic-parity-tiling.md), not an argument that prime-gap parity itself is sufficient. The symmetry of the top bits is not enough: the [Hamming-hole marginal](https://github.com/eliottcassidy2000/math/blob/65421a0c3077cd0b12862591279089f4f10f7a7f/research/weil-even-pool-hamming-deficit-two-hole-obstruction.md) is an example where compatible marginal data need a second, genuine multi-coordinate obstruction.
