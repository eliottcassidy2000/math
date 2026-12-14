# Exact all-output stopping precision on elementary Frobenius clocks

**Proved reduction using Hardy's sharp primitive results.** Let H=(C_p)^k, k≥1, over an unramified integer coefficient ring O with residue field of size q. In the zero-augmentation seed branch, the smallest comparison exponent r forcing the retained stencil to vanish modulo p^e, for any e≥1, is
```
r_stop(e) = p(e−1) + S + 1,
S = max(k,2k−3)             if p=2,
S = max(k(p−1),pk−2)        if p is odd.
```
The witnesses at one digit below the stop can be taken over ordinary integers. This extends [the exact four-slot filtered contrast](https://github.com/eliottcassidy2000/math/blob/453e209fe1eadf7cb80bdd683393bbaecd677a1a/research/rule90_four_cycle_exact_finite_frobenius_lift_counts_20261214.md#sharp-filtered-stopping-digit-not-just-the-last-bad-seed) to all elementary clocks. In particular C₂³ stops exactly at 2e+2, and C₃² at 3e+2. This is not a comparable slope assertion on clocks of exponent p² or higher.

## Scaling proof

On an elementary clock sigma(U) is the scalar unramified Frobenius of its augmentation. If the augmentation w is zero mod p and the comparison holds mod p^r, then w≡0 mod p^r (otherwise its two terms have valuations v(w) and p v(w), which differ strictly). Subtract w at the identity; this keeps the retained stencil and makes its augmentation integrally zero. Thus the condition in the branch is simply U^p≡0 mod p^r.

If U is nonzero let j be its minimum coefficient valuation and write U=p^j V. The primitive V still has zero augmentation, and the coefficient valuation of U^p is p j plus the coefficient valuation of V^p. [Hardy's binary theorem](https://github.com/eliottcassidy2000/math/blob/936b0734d1b037c3638b8d9b80e55d0313016e48/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md) and [odd-prime theorem](https://github.com/eliottcassidy2000/math/blob/57643aa6e79d2a0cc4beb1fe12ddf2e77ce45b1d/research/hardy_rule90_elementary_odd_clock_sharp_zero_stop_20261214.md) bound the latter valuation by S and provide a primitive integral witness attaining S. For j≤e−1 this gives r≤p(e−1)+S; equality occurs on the witness multiplied by p^(e−1). Zero coefficients or representatives that vanish at the requested precision cause no exception.

## A finite census determines every later precision

Let d=p^k−1, and F_R count zero-augmentation solutions modulo p^R (set F_0=1). Let P_a count primitive such solutions modulo p^a for a≥1. These are literal coefficient vectors, not seed classes or prolongation paths. Then P_a=0 for a>S, and sorting by coefficient valuation gives
```
F_R = q^[d(R−ceil(R/p))]
       + Σ_{0≤j<ceil(R/p), R−pj≤S} P_(R−pj) q^[d(p−1)j].
```
The first term counts vectors divisible by p^ceil(R/p) in the free rank-d augmentation ideal modulo p^R. In each other stratum, divide by p^j to obtain a primitive vector modulo p^(R−j). Precisely its first R−pj digits must satisfy the equation, and there are (p−1)j remaining free digits per coordinate of that ideal. Every modulo-p^R solution has augmentation zero as a residue, so no further scalar multiplicity is owed. In particular the exact tail law
```
F_(R+p) = q^[d(p−1)] F_R      whenever R+p>S
```
follows by dividing every solution at R+p by p and freely lifting the last p−1 augmentation-ideal digits. This generalizes [the elementary binary finite census](https://github.com/eliottcassidy2000/math/blob/1a6de3316930fae477000e5c8a0077779e30f51a/research/rule90_elementary_four_eight_clock_exact_finite_census.md) without requiring a new primitive census at each precision. It does not give the initial P_a numerically for every rank and prime.

**Exact first fixture.** For the binary two-slot clock write U=v(1−J), J²=1. Then U²=2v²(1−J); the primitive stop is S=1 and r_stop(e)=2e. The census is F_R=q^(R−max(0,ceil((R−1)/2))), so F_(R+2)=q F_R. This verifies the valuation division, including the initial residue. The essential operation is the elementary exponent collapse σ(U)=φ(aug U); if σ keeps any nontrivial shift rail, the two terms scale at different powers and the census-period argument no longer follows. No global descent or prime wall implication is asserted.
