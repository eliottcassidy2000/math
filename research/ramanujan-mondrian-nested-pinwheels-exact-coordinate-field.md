# Nested equal-area pinwheels: exact degree of the seam-coordinate field

The [five-tile pinwheel](https://github.com/eliottcassidy2000/each-problem/blob/7ab771d334c85929bd637a2a9de785278762b582/mondrian/fixed-seam-convex-existence-planar-dual-and-integer-obstruction.md) is the first case of a family where fixed seam incidences force a real solution with many independent square roots. This measures full algebraic representation cost, not integer-decision complexity. The [polynomial-bit supplied-seam test](https://github.com/eliottcassidy2000/math/blob/b71447693d8e6bb941363c1cd836f52ca1bcef89/research/mondrian-fixed-seam-integrality-polynomial-bit-algorithm.md) can avoid paying that cost.

## Construction and uniqueness

Take k≥1, N=4k+1 and concentric squares of side s_j=√((4j+1)/N), j=0,...,k. Fill the ring from s_j to s_(j−1) with a clockwise four-rectangle pinwheel. In the outer square's local coordinates set a=(s_j−s_(j−1))/2 and b=(s_j+s_(j−1))/2. The top rectangle is [0,b]×[b,s_j]; use its three quarter-turns for the rest. Their common area is ab=(s_j²−s_(j−1)²)/4=1/N. The central square has area 1/N as well. The ring pieces cover exactly its outer square minus the central open square, up to shared boundaries. This uses the same four-sided separator as the [separating-four-cycle decomposition, Lemma 5](https://pure.tue.nl/ws/files/3390742/1474534208601.pdf), with a specified equal-area rule rather than an arbitrary area assignment.

Keep the two ordered axis graphs and equal tile areas. The [fixed-profile convexity lemma](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) then makes the displayed normalized solution unique. Its coordinates are all (1±s_j)/2, including endpoints, and reveal all s_j by subtraction. Thus the field of even one full axis profile is
```
Q(s_0,...,s_k) = Q( sqrt(m) : 1≤m≤N and m≡1 mod 4 ).
```
For the reverse inclusion of generators, use s_j/s_0=√(4j+1). Consequently no positive integer scaling rationalizes the profile (already √5 occurs). This is not a perfect Mondrian witness: the four rectangles of each ring are congruent.

## Exact degree

Represent positive rational squareclasses by prime-exponent parity vectors. The degree is 2^r, where
```
r = #{p prime : p≤N, p≡1 mod 4}
    + #{q prime : 3<q≤N/3, q≡3 mod 4}.
```
Each prime p≡1 mod4 enters by itself. Among primes 3 mod4 every m≡1 mod4 has even parity, and each odd-exponent prime q>3 in that class must have another such partner, so 3q≤m≤N. Conversely each available q>3 contributes the class of 3q, independently: its q coordinate occurs in no other proposed basis row. These pair rows span the whole even-weight space on the available q's together with 3. This proves the rank formula and hence the degree by elementary multiquadratic theory.

For N=5,9,13,21,41,101,1001 the ranks are 1,1,2,4,8,17,114. Independent parity elimination on factored 1,5,9,... reproduced the formula through N=2001 (501 values). For replay: insert each squareclass as a prime-index bit vector, XOR against earlier pivots until a fresh pivot is found, and compare the pivot count with the two prime counts after each insertion.

A primitive-element encoding for the full coordinate field must name an algebraic number of degree 2^r. Each individual seam coordinate nevertheless has degree at most two, and the list of radical formulas is short. Accordingly this family explains why expanding a common field can be wasteful, not why any decision procedure must be slow. The related [cycle-Witt atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/340cfcb6519d1c8a16427e762b6fcbdfcadd3b63/abstract-concepts/fibonacci-cycle-witt-residue-versus-binary-intertwiner.md) likewise distinguishes a squareclass screen from a discrete realization, but it does not represent this tiling.

## Same linear ledger, different lifts

The enclosed *area numerators* 1,5,9,...,N have a constant difference row and then zero, just as the exact-unit prime-gap branch cools under absolute differences. Nevertheless the seam lift retains all the squareclasses of that simple area ladder. The affine difference row alone cannot encode the arithmetic needed by an integer tiler. This is a typed comparison between two finite constructions, not a transfer of a proof of Gilbreath or of P=NP.
