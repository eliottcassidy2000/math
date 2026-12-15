# A wheel-rough phantom after a frozen actual-prime flank

This separates two issues in the [frozen-flank non-cap result](https://github.com/eliottcassidy2000/math/blob/155a43b734c371984ac81e05607bc528464e60c8/research/gilbreath_unbounded_fixed_depth_with_frozen_actual_prime_flank.md): a real next gap can be huge, while a much nearer *composite* candidate survives every prime in a prescribed finite wheel.

**Unconditional.** Fix a fold depth d≥1, wheel cutoff W, and modulus Q. There exist a fixed flank of d exact normalized half-gaps, a fixed positive even displacement D, and actual consecutive-prime windows with that same flank followed by gaps G→∞ such that:

1. D is a multiple of Q and of every prime ≤W. The phantom endpoint p+D after the last flank prime p is composite but has no prime factor ≤W, and is congruent to p mod Q.
2. For both the actual right endpoint and this phantom, all marked right-arm comparisons in the prescribed cone are positive. Their final half-gap fold heights differ by exactly (G−D)/2, arbitrarily large.

The same statement permits any fixed number of distinct nearby phantom displacements, all larger than the flank diameter.

## Proof

Choose a finite admissible bank of offsets in [0,B] large enough for the Maynard–Tao theorem to supply at least d+1 prime entries. For instance take sufficiently many multiples of the product of primes at most the bank size. For any larger H, make every position in [0,B+H] outside the bank composite by assigning a distinct prime >B+H to it and fixing the translation by CRT. This leaves the prime forms at bank locations admissible on the resulting progression: none of the imposed primes divides a bank form, and every other local test is the original admissibility check. Apply the [Maynard admissible-family theorem for primes in linear forms](https://www.cambridge.org/core/journals/compositio-mathematica/article/dense-clusters-of-primes-in-subsets/B49458BB98CB2D9C93ACF3BB09B4B08D) to the fixed forms for that H. Translate far enough that all forced composites exceed their assigned factors and all primes exceed W. At least d+1 primes are in the bank, and none lies in the subsequent forced buffer.

Take the last d+1 actual primes in the bank, ending at p. All their consecutive gaps are bounded by B, and their next actual gap G is at least H. Pigeonhole along unbounded H to freeze the d-gap flank (and, if desired, p and G modulo any fixed further modulus). Choose an even multiple D of the required moduli exceeding (d+1)B, and retain H>D. The point p+D is inside the forced buffer and is composite, but for each small prime it is congruent to p, hence avoids that prime. Several choices of D use the same argument.

For any boundary input h with h>dB/2, every flank edge value has magnitude at most B/2, so the right-boundary value simply subtracts the next left neighbor at each fold. After d folds the result is h−T, with T the sum of the right edge values in the d-entry flank. Thus the two choices h=G/2 and h=D/2 give the claimed difference. This is an obstruction for a finite wheel or fixed-depth moving flank, not a claim about arbitrary sieve selectors, the prime-2 wall, or an exact altered prime packet.

## Explicit sign-level counterpart

A separately verified pair below 35 million shares every early half-gap and ordered prime residue mod 60. The two rows below are consecutive-prime windows:
```
10764779 10764821 10764827 10764847 10764857 10764863 10764869 10764889
33318359 33318401 33318407 33318427 33318437 33318443 33318449 33318529
```
First six half-gaps are (21,3,10,5,3,3); the final one is 10 versus 40. All signs in folds one through five agree; the final signed comparisons are −4 and +26 (magnitudes 4 and 2 modulo six). The colder candidate in the second window, 33,318,469, is **3,217·10,357**, with both factors prime. A wheel through 3,216 would not reject it even with the exact six-gap flank and window span at most 170. Its compositeness is only identified at the endpoint stage; an oracle allowed to fully test primality can of course reject it. See [the first explicit pair and conditional all-depth sign extension](https://github.com/eliottcassidy2000/math/blob/ed13e4a40546f8258ac26489d6a39b2db2d94307/research/fermat-gilbreath-actual-primes-five-signed-folds-sixth-alias.md).
