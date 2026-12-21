# Exact capped ±1 wheel cooling for every modulus

**PROVED.** Extend the [multiple-short-gap cutoff](https://github.com/eliottcassidy2000/math/blob/f9fbd9f019a471e09c89a8ddabad634b1885cc51/research/nemenyi-gilbreath-two-wheel-multiple-exception-cutoff.md). There is no need to assume r≥2s+3. Furthermore an even abstract modulus has a different cutoff, governed by an all-ones Pascal row rather than a power-of-two row.

Use the normalized gap alphabet {0,1,2}, with 0 as the negative extreme and 2 as the positive extreme. By the [midpoint barrier](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md), a hot apex (value 2) has no midpoint in its support. On the extreme words impose at most s negative steps, s≥1, and interpret the extremes as steps −1,+1 mod r. Require that the prefix sums omit a residue mod r. Set d=r−3+2s. The exact first depth at and beyond which every eligible apex is cold is:

| Case | First cold depth |
|---|---:|
| r=3 | 2 |
| odd r≥5, d a power of two, s odd | d |
| odd r≥5, d a power of two, s even | d−1 |
| even r≥4, d=2^k−1 and s even | d |
| all other r≥4 | d+1 |

The new even-modulus case is a statement about the walk model. Actual positive even prime gaps cannot represent odd unit steps modulo an even modulus. Odd composite moduli are also covered here as abstract walks, without asserting that their entire omit-one-residue condition follows from primality. The prime-wheel cases retain the usual necessary interpretation.

## The moving negative step

The walk visits an integer interval, so its range is at most r−2. At the maximum possible length d+1 it has exactly s negatives, begins at its minimum, and ends at its maximum. Its ordered zero-based negative positions j_a obey 2a−1≤j_a≤r−4+2a. Conversely these inequalities suffice: they check the heights just after and before the negative steps, and the intervening positive runs are monotone.

For r≥5 one can toggle the status of any neighboring interior indices j,j+1 by moving one negative between them while keeping the others fixed. Take a=min(s,⌊(j+1)/2⌋). Both positions lie in the a-th allowable interval: before capping a its two positions lie between 2a−1 and 2a+1, and when capped the upper bound is d−1. Fix all earlier negatives at their own lower bounds and later ones at their own upper bounds. When r=4 the same move works for every interior pair with j odd, taking a=(j+1)/2.

The hot test at positive depth is the Lucas parity of the negative positions. For odd r≥5, d is even; if d is not a power of two, some interior even positive set-bit weight is visible but the next odd position is invisible. The move toggles heat, with no constraint linking r to s. For even r, d is odd; if d is not all ones, its support is a proper union of pairs {2u,2u+1}. The two end pairs are included. Across an interior boundary from a visible pair to an invisible pair, the left index j is odd, so the move works even for r=4. In both cases a hot maximal word exists and no longer extreme word exists.

## Rows whose interior cannot be read freely

If d is a power of two, the maximal row only reads its two endpoints. They are positive, so that row is cold. One row earlier the word has length d and still needs exactly s negatives (one fewer would have drift r−1). Its Pascal support is full, so it is hot precisely when s is odd. An eligible word at that length is obtained by truncating a maximal word.

If d=2^k−1 in the even-modulus case, the maximal row already has full support. It is hot precisely when s is odd. If s is even, go one row earlier: the support there reads the even positions. For odd r with power-of-two d and even s, similarly go to depth d−2, which also reads the even positions. In either case use first negative j_1=1 or 2 and later negatives j_a=2a+1 (a≥2). The exceptional even-s branch requires r≥6 for even r and r≥7 for odd r. Thus all these positions fit; after the second and each later negative the height is two, and the final climb ends at r−3 or r−4 respectively. Heights before those negatives are at most three. Both candidate walks stay in the allowed interval, and moving the first negative toggles heat. For r=3 the range is at most one, so all extreme words alternate and their second differences vanish; the length-two alternating word is hot at depth one.

A cold whole row stays cold because the admissibility restrictions pass to subwords and absolute difference preserves {0,1}. This completes the sharp cutoff proof. For examples outside the earlier hypothesis, r=7,s=6 cools at 15, with a hot word at 14. In the abstract even wheel r=6,s=2, depth 7 is cold although length-eight extreme words still exist; depth 6 is hot. The finite DP check over r=3,…,18 and s=1,…,24 agrees with the formula at the first cold and last hot depths. None of these witnesses assert occurrence in actual consecutive primes.

## An all-prime-wheel sharpness construction for any distinct odd primes

Let r≥5 and q≥3 be distinct primes, set s=q−2, and let L be the length of a last-hot word from the theorem. Let W be the product of all primes at most L+1 other than q,r. Choose positive A<B, both multiples of 4W, such that A≡1, B≡0 modulo q and A≡−1, B≡1 modulo r. These conditions are compatible by CRT; taking both multiples of 4 makes the midpoint even. The last-hot extreme word on A,B misses a residue modulo q because it contains at most q−2 negative steps. It misses one modulo r by construction. At every prime dividing W all offsets are zero, and at primes larger than L+1 there are too few offsets to cover every residue. Thus the last-hot witness passes **every** prime wheel in these infinitely many CRT-lifted alphabets. This generalizes the [small q=5,r=13 all-wheel witness](https://github.com/eliottcassidy2000/math/blob/d9d9ac7d3cdc3487898743cbaf0744a0bff78a24/research/littlewood-gilbreath-two-wheel-shifted-power-two-cutoff.md), without optimizing the alphabet size.

Conditionally on Dickson's conjecture, each chosen witness is realized by infinitely many actual consecutive-prime runs. For every interior offset that is not a prime endpoint, take a distinct new prime larger than the full span and prescribe that offset to be divisible by it. CRT produces a progression of starts; none of the endpoint forms has a fixed prime divisor, by the all-wheel test and the choice of new primes. Dickson makes the endpoints simultaneously prime infinitely often, and the guarded interior values are then composite. This is conditional sharpness for actual primes, not a recurrence or renewal proof.
