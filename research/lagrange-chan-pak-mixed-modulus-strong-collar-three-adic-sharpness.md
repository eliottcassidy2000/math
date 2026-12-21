# A strong collar for every modulus, and the exceptional role of three

[Hadamard's reversed-arc collar](https://github.com/eliottcassidy2000/math/blob/4b8315bb7e39c9b2e6e26e5c5207fb22ae6d457c/research/hadamard-chan-pak-strong-tournament-modular-collar.md) preserves the Hamiltonian count H to binary precision because transitive padding multiplies the correction P by powers of two. There is an exact obstruction to making this same correction vanish at three by inserting a multiplicative pad. Changing the opposite leg of the directed triangle, as in [Weil's two-register wrapper](https://github.com/eliottcassidy2000/math/blob/78d620b965de7bfba38dc57fbd5a2fe5d2c8421b/research/weil-chan-pak-same-order-strong-wrapper-noisy-readout.md), bypasses the obstruction. This is the distinction between recovering a legal modular output and representing the exact original count in the [reachable-transcripts card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reachable-transcripts-versus-linear-cut-rank.md).

## An unavoidable mod-three relation

For any m-vertex tournament, the ordered two-path-cover count satisfies
```
P(T) ≡ (−1)^m H(T) (mod 3).
```
In the [Grinberg–Stanley odd-cycle expansion](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf#page=14), H is the one-color specialization and P the two-color specialization (including empty slots). Each allowed permutation has only odd cycles, so its number of cycles has parity m. Passing from one to two colors multiplies its contribution by 2 raised to the number of cycles, which is (−1)^m mod 3. In particular **no** ordinal pad B can have 3 dividing P(B) while H(B) is a unit modulo 3. This says nothing against using other collar architectures.

## A single normalized strong count for any modulus

Append k ordinal vertices to T, then put that block, a singleton, and a transitive v-vertex opposite leg around a directed triangle. All blocks are nonempty. The resulting strong tournament W has m+k+v+1 vertices and
```
H(W) = A H(T) + B P(T),
A = 3−2^v,   B = 2^k(2^v−1).
```
This follows by dividing paths into neither, either, or both large modules split around the singleton; the double split must be included. Let the desired modulus be 2^a 3^b U with gcd(U,6)=1. Set k=a. Choose v a positive multiple of ord_U(2) (take that order as one at U=1); when b>=1 require v also a multiple of 2·3^max(0,b−2). On the 2- and U-parts B vanishes and A is a unit. On the 3-part, v is even, A≡2 mod 3, and by lifting the exponent 3^(b−1) divides B. The preceding relation gives H(W)≡(A+(−1)^m B) H(T) mod 3^b. This multiplier is a unit because B≡0 mod 3. CRT combines the known multipliers into a unit modulo the full modulus. This preserves arbitrary composite precision from one strong tournament without any prime classification of good pads.

For mod 27 alone, an opposite leg of size six and k=0 suffice for every host: A=−61 and B=63, so the normalizing multiplier is 2 at even m and 11 at odd m modulo 27. Treating P as unconstrained would instead demand 2^v≡1 mod 27, first at v=18.

## Sharp transitive opposite leg at 3^b

For each fixed host size m>=3, a transitive triple and a cyclic triple have (H,P)=(1,8),(3,12). Append m−3 ordinal singletons to both. Their determinant is −12·2^(m−3), of valuation exactly one at three. If A H+B P agrees with the *same known multiplier* times H for every m-vertex host modulo 3^b, eliminating that multiplier on these two witnesses forces 3^(b−1) | B. For b>=2 this is exactly the necessity that v be a multiple of 2·3^(b−2); since 2^k is a unit at three, padding cannot lessen it. The construction attains this least opposite-leg length even with no padding. At b=1 and k=0 the least v is one for even m and two for odd m (the one-vertex leg has multiplier 1+(−1)^m); if charging total extra vertices, adding one ordinal vertex instead also works for odd m.

The result is for normalization modulo a prescribed modulus and for a specific transitive opposite-leg design, not exact count attainment or universal optimality among strong completions.
