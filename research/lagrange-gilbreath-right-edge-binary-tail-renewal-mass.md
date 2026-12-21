# A binary right-edge tail pays the next Gilbreath fold

**PROVED for finite nonnegative integer tapes; reduction for the prime array.** In the [right-edge aperture model](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md), suppose the old right edge is binary from depth b. Let h be the number of 1s in the entire old suffix starting at b, and H the value entering that suffix after the new half-gap has passed the first b drivers. Then:

1. The new apex is at most one **iff** H≤h+1.
2. Whenever it is at most one, none of the *new* drivers from depth b onward can overload. In the new edge these drivers need not yet be binary at b.
3. The sum T of those new drivers is at least
```
H(H+1)/2 + floor((h-H+1)/2).
```
This lower bound is exact among binary suffixes with h ones in the absence of a fixed suffix length (take a suffix of just h ones).

This complements the [million-append truncated replay](https://github.com/eliottcassidy2000/math/blob/a62ddc38acc4acd09c5d3ffc449cf4c6b9c2e82d/research/hadamard-gilbreath-million-right-edges-window600.js): once a binary tail is known, an explicit count of its ones controls renewal, without bounding every deep driver separately.

## Proof

A zero driver repeats the current value. A one driver takes H>1 down by one and subsequently toggles between zero and one. Thus the outputs at the suffix entry and immediately after its h one drivers have the same values as the fold on h consecutive ones. The rest are extra repeats of nonnegative values. This proves the apex condition and the mass formula (the descending staircase down to one, then alternating zeros and ones; for H=0 it just alternates from zero).

For any new suffix driver y≥2, the later output values must include y−1,y−2,…,1 if the apex is binary. Their sum is at least y−1, so y is no larger than one plus the sum of all later drivers. New drivers 0 and 1 never overload. This also explains why using only the largest height misses a lower bound: every descending staircase pays at least its own triangular mass.

## Moving cutoff with a local amplitude cap

Suppose all old drivers, the entering gap, and the following hypothetical gap are ≤B, with B≥1. All new drivers are ≤B by the absolute difference rule. If h≥max(0,2B−3), then H≤h+1 and the lower bound on T is at least ceil(h/2)≥B−1. Hence every new driver before b is paid by the new suffix; no new driver after b overloads by point 2. The following gap is ≤1+T, so it and every smaller hypothetical following gap pass the new aperture.

The elementary estimate T≥ceil(h/2) follows by treating H=0 directly; increasing H by one changes the displayed expression by H+1 plus a floor change of either −1 or 0. If a binary tail's longest zero run is R, any prefix of at least (R+1)max(0,2B−3) of that tail already guarantees the required count of ones. This gives a concrete role for the user's parity-run target **after** binary entry, not an unconditional bound on prime gaps.

**Scope and obstruction.** A cap B can be taken as a maximum of half-gaps in the relevant finite cones, or from a separate envelope bound. A Cramér-scale cap alone neither produces a moving binary-entry depth nor supplies sufficiently many ones past it. The lower bound also applies conditioned on the actual H, which can be far cheaper than the amplitude-only rule. The open step is to certify enough mass for actual consecutive prime right edges uniformly.
