# On the published 42-tile profile, balanced aspect search recovers a factor

The [entire area spectrum](https://github.com/eliottcassidy2000/math/blob/dcb90cee8da7c36e17fccc8f46bbf76435a4ccd1/research/mondrian-42-profile-all-integral-rectangle-areas-without-factoring.md) makes unconstrained construction easy. The [three-port search](https://github.com/eliottcassidy2000/math/blob/a3fcc0726c901c243779fde5314d31e2ae7ed407/research/mondrian-three-port-height-grid-divisors-and-semiprime-search.md) makes a divisor hard to find in a restricted height-only problem. Here the restriction is an actual near-square aspect window, and the output is an integral, pairwise noncongruent tiling of a rectangle with the *published fixed profile*, not just a star placement or an abstract list of forbidden divisors.

## Statement

Let S=1366041600 be the published square side. Given a binary semiprime M=pq promised to have S<p<q and q/p<56/55, ask for a realization of the same normalized 42-piece layout with integer coordinates, area S² M, and aspect
```
55/56 < height/width < 56/55.
```
There are exactly two possible ordered box dimensions: (S p,S q) and (S q,S p). Both have perfect equal-area realizations. Given either realization, factoring M on this promise is just reading H/S or W/S. Conversely the factors and the fixed coordinate table produce the realization in polynomial bit time. The corresponding promised existence decision is always YES. Dropping the aspect restriction allows a trivial highly elongated construction.

## The divisor window is exact

The [primitive grids](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) are W0=381150 and H0=2257920, with S/W0=3584, S/H0=605 and C=3584·605=2168320. Every integral realization in this profile has width W0(C M/d) and height H0 d for some positive divisor d|C M. The primes p,q do not divide C. If d contains neither then H/W≤(H0/W0)C/M, below 55/56. If it contains both then H/W≥(H0/W0)M/C, above 56/55. So d=e p or d=e q with e|C. For these two cases,
```
H/W = (e/605)^2 · (p/q or q/p).
```
Since both the required ratio and p/q or q/p are strictly between 55/56 and 56/55, it follows that 55/56<e/605<56/55. The nearest divisors of C below and above 605 are 560 and 616=605·56/55. Therefore e=605 is forced. These extreme values can be checked by trial division (C is a fixed constant); the proof does not factor M.

## The two box dimensions really work

Stretch the published square anisotropically by p and q. Integer coordinates and equal areas are automatic. Oriented congruence is preserved by any positive stretches and could only occur if it already occurred in the published tiling. A newly swapped pair would require p/q to be a ratio of two positive published tile side lengths, each ≤S. This is impossible because the reduced numerator and denominator of p/q both exceed S. Thus neither of the two near-square choices is blocked by a shape collision.

Example: p=1366041601 and q=1366041617 are prime by trial division and meet the promise. Enumerating the 120 fixed divisors e|C and the four semiprime components 1,p,q,pq gives only d=826455168605 and d=826455178285 in the window, and the two box sides are 1866069654296601600 and 1866069676153267200. The example enumeration is a check of the arithmetic, not the general search algorithm.

This is a factoring equivalence on balanced-semiprime inputs for a marked *search* problem, not NP-hardness for general factoring, a theorem about unmarked square existence, or a route that would imply P=NP. The aspect mark plays the same type of role as a narrow named interval in the [capped-prime start sieve](https://github.com/eliottcassidy2000/math/blob/a98e294f84e83f60e772864cf0c2e92e0bb7e9fc/research/prime-run-cap-fourteen-starts-through-10e56.md): unconstrained size is not the right test once one informative window has to be met.
