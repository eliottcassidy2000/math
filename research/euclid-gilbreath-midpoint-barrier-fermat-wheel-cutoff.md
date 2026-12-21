# A midpoint barrier and an exact Fermat-wheel cutoff for Gilbreath gap rows

This extends the ordinary maximum-cone observation in the [binary-lane archive](https://github.com/eliottcassidy2000/math/blob/14ab1806f9a8ad62e9bddb70fab6b3e6b6d520e8/research/gilbreath-binary-lane-exact-maximum-survival.md) and the [cap-seven integer Rule 90 certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md). No leading-wall implication or result about the number of Fermat primes is claimed.

## A cap certificate with an interval mark, not an exact value

Take a finite absolute-difference triangle whose base entries lie in {0,M} ∪ [d,M−d], where 0<d≤M/2. If the base of a cell contains at least one entry from the marked interior interval, the cell is ≤M−d. It is enough to know the marked positions, not the interior values or the extreme bits.

Induct on depth. If both parent bases meet a mark, both parents are in [0,M−d]; their difference remains there. If just one does, its only marked input lies at the outer endpoint excluded from the other base. Along that marked endpoint's cone edge, the only updates are comparing with 0 or M, since every other input is extreme. Thus the marked parent's value is either the endpoint value x or its reflection M−x, both in [d,M−d]. Comparing with an extreme leaves it in the same interval. If neither parent meets a mark, the cell is exactly M times the Pascal XOR of its extreme bits. For a single mark at an outer endpoint the bound M−d is sharp at every depth: put x=M−d at that endpoint and 0 everywhere else.

At d=M/2, the observation says that on the normalized alphabet {0,1,2}, **only a cone with no midpoint can be 2**, and there the exact decision is the Lucas XOR. This is an all-depth test of a top-row condition, not an extrapolation from a finite stencil census.

## Two-prime wheel: the cutoff detects a Fermat prime exactly

Let r≥5 be prime. Use an arithmetic progression of positive even full gaps A,(A+B)/2,B, all even, with A<B, A≠0 mod 3, B=0 mod 3, and A≡−B≠0 mod r. The r=5 example is {2,10,18}. Normalize a=(gap−A)/((B−A)/2), so the alphabet is {0,1,2}. Restrict to words whose consecutive-prime offsets avoid at least one class modulo 3 and one modulo r; this is necessary for actual runs with every prime >r. The exact smallest depth at which every wheel-admissible apex is in {0,1} is

    r−1 if r−1 is a power of 2,
    r   otherwise.

A hot apex 2 must come from A/B alone. Modulo 3 there is at most one A: with two A steps the offsets include 0,A,2A mod 3, since B is zero. Modulo r, take B as a unit step +1 and A as the step −1. For a word of length L with one A, its prefix sums form a consecutive interval of integers. Their range is L−1 if A is an endpoint, L−2 if A is interior. With no A the range is L. So at depth r−1, when L=r, any admissible A/B word has one interior A; every such word passes both wheels. At depth r none do.

In an A/B word with one A, positive-depth parity of a/2 equals the parity impulse at its A index (the constant all-B mask vanishes). At depth r−1 the impulse is visible at an interior index iff r−1 has at least two set bits, by Lucas. At depth r−2 the word consisting of r−2 copies of B followed by A passes both wheels, and the endpoint is visible. This proves sharpness: once all apexes of a class are binary they stay binary under the next absolute difference, and each subword of a wheel-admissible word also passes. If r is prime and r−1 is a power of two, its exponent is itself a power of two by the elementary odd-factor factorization of 2^k+1. Thus the one-step improvement occurs exactly at the Fermat-prime wheels, without making any claim of primality at untested rungs.

## Actual primes at r=5

For actual consecutive primes >5 with gaps drawn from {2,10,18}, every normalized depth-four row is binary and all later available rows are ordinary Rule 90 (multiply by 8 to obtain the full-gap differences). Depth four is sharp even for actual primes:

    74453, 74471, 74489, 74507, 74509
    gaps 18,18,18,2 -> 2220 -> 002 -> 02 -> 2.

Trial division through 273 verifies these five endpoints and the absence of any interposed prime. An independent sieve through 500,000 found 243 four-gap windows in this alphabet with all primes >5, six hot at depth three; all 60 five-gap windows were cold at depth four. The wheel theorem, not the scan, gives the uniform conclusion. For larger r the sharpness witnesses are only two-wheel admissible; they are not asserted to occur among actual consecutive primes.
