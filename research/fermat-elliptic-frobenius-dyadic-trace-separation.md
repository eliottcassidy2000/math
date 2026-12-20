# Exact binary precision of the Frobenius power traces

This follows the [marked K₄ trace formula](https://github.com/eliottcassidy2000/math/blob/45ecd6aa2261b54515bb2c3014cca83cb653f0e6/research/fermat-paley-marked-k4-elliptic-frobenius.md). The equal-price orientation work of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) and [Euler](https://github.com/eliottcassidy2000/math/blob/08a00de9fc371927db32f91cce419efc14bc95cc/research/euler-elliptic-optimal-distance-exact-moments.md) also separates pairwise signatures from scalar reads, but on a fixed elliptic point group. This note instead compares the arithmetic power traces of two elliptic charts.

Fix odd q. Define D₀(X)=2, D₁(X)=X and D_{n+1}(X)=XD_n(X)−qD_{n−1}(X). For a curve with trace a over F_q, its trace over F_{q^n} is D_n(a), by the two Frobenius roots (equivalently, the unnormalized angular terms in the [December 19 BSD manuscript's finite Frobenius score](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex)).

Let a,b be even and congruent mod 4. Put v₂(0)=∞. The exact separation is

    v₂(D_n(a)−D_n(b)) = v₂(a−b)                         (n odd),
    v₂(D_n(a)−D_n(b)) = v₂(a²−b²) + 2(v₂(n)−1)          (n even).

In particular this applies to every pair from the same marked Paley triangle type: the base traces are even and congruent even mod 8. All odd extension degrees preserve exactly the same binary separation. All even degrees are blind to twist sign, and each doubling after the first loses precisely two more low bits of separation when the square traces differ.

## Proof

For odd m, D_m is odd as a polynomial. Its linear coefficient is odd: putting X=0 gives D_{2r}(0)=2(−q)^r, so D'_{2r+1}(0)=2(−q)^r−qD'_{2r−1}(0), with D'_1(0)=1. Consequently the difference quotient (D_m(a)−D_m(b))/(a−b) is odd for even a,b, since the higher terms have degree at least 3. Apply it also to (a,−b) to obtain the exact valuations of both difference and sum. Equal inputs, including b=−a for the sum, give infinity directly.

The two roots yield D_{2t}(X)=D_t(X)²−2q^t. Hence at the first doubling the difference factors into the previous difference and sum, giving v₂(a²−b²). After that, D_{2m}(a), D_{2m}(b) both equal 2 mod 4 and are equal to each other mod 8: D_m(a)≡D_m(b) mod 4, and the two squares are equal mod 8. At every further doubling these conditions persist, so the sum of the two terms has valuation exactly 2. Each successive factorization therefore adds exactly 2, as claimed.

## Separation on the eight-bin board

The F₁₉ cyclic charts with λ=2 and λ=8 have base traces 0 and −8. Their integer extension-trace gaps have valuations 3 at every odd degree, 6 at degree 2 (indeed both power traces are computed by a²−38), 8 at degree 4, and 10 at degree 8. Thus a binary measurement through modulus 16 separates the charts at all odd degrees but no even degree. For the F₇ cyclic charts λ=3 and λ=5 the base traces are +4 and −4: every odd degree still distinguishes them at modulus 16, whereas every even degree is exactly the same even with unlimited precision.

A direct BigInt check covered 148,480 instances: odd q from 1 to 31, even a,b from −16 to 16 with a≡b mod 4, and degrees 1–64. This is an elementary local statement, not a rank argument or a claim about the point-group orientation frontier.
