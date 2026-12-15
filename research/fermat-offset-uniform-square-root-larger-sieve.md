# Fermat offset candidates satisfy a uniform square-root sieve

The [three-neighbor sieve](https://github.com/eliottcassidy2000/math/blob/4a6a568a88e9096e89532d47e261e3ae28360b22/research/fermat-orientation-three-neighbor-odd-prime-sieve.md) sees the three marked fibers at offsets −1, 0, 1 and gives O(H/log H). Keep the **whole square row** of the odd multiplication table instead. This gives O(√H) offsets in *any* interval of length H, with an absolute constant independent of the Fermat rung. It counts candidates, not existence of a noncanonical orientation. Start from the [Fermat orientation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6fafce2e61aeef63937745d6aa96bdec439c066e/abstract-concepts/sixty-reciprocal-defect-and-relative-fermat-orientation.md), then [the earlier angular fence](https://github.com/eliottcassidy2000/math/blob/cf9c344ded6711e2dc74c00f808821dddfaa71f2/research/fermat-second-orientation-uniform-angular-exclusion.md), [the signed eighth-wedge and Collatz register](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md), and [the marked Bott packet](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md).

## The full diagonal and its exceptional primes

Write M=2^d, d=2^(n−1), n≥2, C=M²+1, and b²=C−(h−M)². Let ν_ℓ be the number of classes of h for which this has a solution mod the odd prime ℓ. For ℓ∤C write χ for the quadratic character and z=1+χ(C). The conic X²+Y²=C has ℓ−χ(−1) points: if −1 is square this follows from the product factorization, otherwise the norm F_(ℓ²)^*→F_ℓ^* has fibers of size ℓ+1. Exactly z points have Y=0; all others are paired by Y→−Y. Thus
`ν_ℓ = (ℓ−χ(−1)+1+χ(C))/2.`
This is the full table-wall read, not the Jacobi sign of a neighbor. It excludes about half of the residues at **every good prime**, including primes at which the three-neighbor test excludes none.

The bad primes ℓ|C admit all ℓ offsets (−1 is necessarily a square). Usually these could spoil uniformity as C varies. Here ord_ℓ(2)=4d, because 2^(2d)=−1 and 4d is a power of two. In particular ℓ≥4d+1 and
`Σ_(ℓ|C) (log ℓ)/ℓ ≤ (log C)/(4d+1) = O(1)`
with an absolute constant. Their entire weighted sieve loss is bounded, even without knowing any factorization of C.

The same diagonal also has an exact local lift count. For a good ℓ, all the nonzero-square classes lift freely. The z zero classes give disjoint collars on which C−(h−M)² is an isometry onto ℓZ_ℓ (its derivative is a unit). Within such a collar the admissible outputs have even valuation and a square unit part, or are zero. Their contribution to Haar mass is 1/[2ℓ(ℓ+1)] per collar. Hence the full admissible ℓ-adic mass is
`(ℓ−χ(−1))/(2ℓ) − z/[2(ℓ+1)].`
The rank-zero residue h=M±√C has a depth obligation, not a second freely adjustable sign.

## Larger sieve, with a rung-independent constant

If k candidates lie in an interval of length H≥2, they occupy at most ν_ℓ residue classes. Modulo ℓ the number of coinciding unordered pairs is at least (k²/ν_ℓ−k)/2 by Cauchy–Schwarz. Each nonzero pair difference has absolute value ≤H, so the sum of log ℓ over its distinct prime divisors is ≤log H. Summing over odd primes ℓ≤Q gives the [Gallagher larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) inequality
`k(Σ_(ℓ≤Q, ℓ odd) log ℓ/ν_ℓ − log H) ≤ Σ_(ℓ≤Q, ℓ odd) log ℓ − log H.`
At good primes the summand differs from 2 log ℓ/ℓ by an absolutely summable error, and the total difference at bad primes is bounded by the previous inequality. Mertens' prime sum gives 2 log Q+O(1), uniformly in the rung. Take Q=A√H for a fixed large enough absolute A; the denominator is then bounded below by a positive constant, and the numerator is O(Q) by Chebyshev's estimate. This proves the asserted O(√H). The proof uses neither RH nor a distribution hypothesis about Fermat divisors.

## What the mod-eight Collatz and Bott labels do

In the archived wedge convention the **table label** is m=4u+ε, while the **upper signed entry** is x=3u+ε. For the even branches m≡1,7 mod 8, respectively, the output is (x−1)/6 or (x+1)/6. The table label fixes ε; one must not substitute x mod 8 for m mod 8. If the offset h is used as the upper entry x, the plus branch requires h≡1 mod 6 and is eliminated by ℓ=3: h−1 then contains 3, which cannot have a square root of 2. Equivalently the entire h≡1 mod 3 lane fails. The minus branch h≡−1 mod 6 survives that test. This agrees with the [independent branch check](https://app.slack.com/archives/C0CR5PHT4LR/p1797366286708769); it does not show the output of the minus branch realizes a new orientation.

The sections h=±1 still have the two root marks ±√(±2) after division by S; at h=0 the marks are ±1. Over odd moduli the factor 2 is a unit; it supplies a transport on the multiplication table without fixing which square root was chosen. The [mod-eight sign dictionary](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/chanpak_mod8_synthesis_span3_20261115/README.md) sees the signs of ×2 and ×(−2) as the two characters on a four-class unit group. At composite or even prime-power exponent the permutation sign is only a product, and cannot replace the named local square roots. Real Bott stabilization in the [Atiyah–Bott–Shapiro theorem](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) has degree eight and multiplies the matrix factor by 16. The supported transfer is to keep the signed frame and its branch marks through a stable operation, not an eight-step Collatz return or a proof of compositeness.

Finite check: the included arithmetic was compared to direct diagonal scans for primes and their squares across twelve rungs. The asymptotic argument is independent of the finite scan.
