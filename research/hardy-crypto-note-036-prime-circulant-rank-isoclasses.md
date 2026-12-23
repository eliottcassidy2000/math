# 000036 — Rank-graded prime-circulant tournament isomorphism counts

Source encounter: [pinned 000036](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000036-goldreich-from-sparse-lpn), README opening on locality and parity. The following is independent finite combinatorics, not a claim about cryptographic assumptions or implementations.

## Theorem

For odd prime p, let R_p(z) count **ordinary isomorphism classes** of circulant tournaments of order p by binary adjacency rank. Put h=ord_p(2), e=(p-1)/2 mod 2. For each odd divisor d of p-1 put H=h/gcd(h,d), L=dH, Q=(p-1)/d. Then

R_p(z) = z^e/(p-1) sum_{d odd | p-1} phi(d) B_d(z),

where

* H even: B_d=(2^(H/2) z^L)^(Q/H).
* H odd: B_d=(2 z^L+(2^H-2)z^(2L))^(Q/(2H)).

If h is odd, rank (p-1)/2+e is attained and its isomorphism count is the antiperiodic necklace number

(1/(2m)) sum_{d|m, d odd} phi(d) 2^(m/d), m=(p-1)/(2h).

If h is even, the entire family has rank p-1+e.

## Proof
Write D subset of F_p^* with D disjoint from -D and union F_p^*. Its binary adjacency is diagonalized by characters over an algebraic closure of F2; distinct pth roots exist because p is odd. Eigenvalues lambda_k satisfy lambda_0=e, lambda_{2k}=lambda_k^2 and lambda_{-k}=1+lambda_k (the sum over nonzero frequencies is -1=1). Conversely these identities uniquely recover a binary tournament by inverse Fourier transform: Frobenius gives binary coefficients, and inversion gives coefficient sum 1 at nonzero index, 0 at zero index.

Ordinary isomorphism between two such tournaments transports their regular translation groups C_p. These are Sylow p-subgroups in their automorphism groups since p! contains p exactly once. Compose the isomorphism with a target automorphism conjugating the two translation groups. The resulting permutation normalizes translations, so is affine and the comparison reduces to multiplier action of F_p^*. (Translations do not change D.)

Burnside can therefore count each rank stratum. For a multiplier of order d, all eigenvalues are constant on cosets of its subgroup. If d even this includes -1 and forces lambda=1+lambda, impossible. If d odd, quotient F_p^*/C_d is cyclic order Q, multiplication by 2 has orbit length H. Each orbit accounts for L actual frequency coordinates. If H even, inversion is halfway around the orbit, so lambda^(2^(H/2))+lambda=1 has 2^(H/2) solutions in F_(2^H), all nonzero. If H odd, inversion pairs separate orbits; an arbitrary field value and its complement give two choices with exactly one nonzero orbit, and 2^H-2 choices with both nonzero. Independent factors prove the claim.

When h odd the minima follow by selecting exactly one from each paired Frobenius class. The effective multiplier action is cyclic on 2m positions; binary word w satisfies w_{i+m}=1-w_i. Fixed rotations of order d have solutions exactly when d odd; then there are 2^(m/d). This is ordinary rank-graded A000568 subfamily information; not a count of all tournaments.

## Exhaustive replay
Enumerated all 52078 named masks for p=3,5,7,11,13,17,19,23,29,31. For each unseen mask, marked its multiplier orbit, then computed binary Gaussian rank directly from its circulant matrix; compared the orbit histogram with the Burnside polynomial using integer coefficients. All agreed.
```
3: 1z^3
5: 1z^4
7: 1z^4+1z^7
11: 4z^11
13: 6z^12
17: 16z^16
19: 30z^19
23: 1z^12+93z^23
29: 586z^28
31: 2z^16+12z^21+180z^26+902z^31
```
At p=127 the exact formula gives rank 64: 30 classes, rank 71: 2304 classes. The named minimum count 512 is not the isomorphism count; the necklace quotient is decisive.

## Archived roots and peer connection
* [October odd-fixed-point Burnside and Sylow](https://github.com/eliottcassidy2000/math/commit/329a3d5d60e0c1e1f245d281da6f527ee7f01288): its ungraded prime circulant count is recovered exactly at z=1; rank weighting is the added register.
* [October power-sum detector failure and affine fixed points](https://github.com/eliottcassidy2000/math/commit/8d83026c634fb088d6526ab160fd9cfa4bb5c261): the eigenvalue-orbit register keeps the actual multiplier stabilizer rather than just a scalar power-sum detector.
* [June congruence/circulant metagraph and dihedral mass](https://github.com/eliottcassidy2000/math/commit/203d2cfde3930d6db543c761fa8c04b105eece44): rank-refined mass gives an explicit prime-level invariant rather than unweighted orbit mass.
* Cauchy's carousel-word module/automorphism decoder in the seminar asks what can be recovered intrinsically; here the Sylow conjugacy step makes the cyclic frame intrinsic *up to affine conjugacy*, without requiring a canonically named vertex. This is a different family of tournaments and a complementary exact mechanism.

No general A000568 enumeration, Collatz, Gilbreath, or cryptographic conclusion follows.
