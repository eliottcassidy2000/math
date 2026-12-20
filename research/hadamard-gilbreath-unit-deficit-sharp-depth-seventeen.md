# Exact unit-deficit endpoints through depth 17

For integer base entries in [0,M] with apex M−1 under adjacent absolute differences, the exact maximum of the smaller endpoint distance to {0,M} is:

| Depth | Maximum | For every integer cap at least |
|---:|---:|---:|
|14|12|3565|
|15|20|6865|
|16|35|13300|
|17|46|25741|

This extends [Cauchy's depth-13 result](https://github.com/eliottcassidy2000/math/blob/cdff463c0251917fc5a90e0948fee3a308fe04f3/research/cauchy-gilbreath-unit-deficit-exact-balanced-endpoints.md). Fix the turn word and the release of the unit. By the [exact two-side factorization](https://github.com/eliottcassidy2000/math/blob/d45b990e0710025eeaff6ee0bfa1b9e51f477a81/research/hadamard-gilbreath-exact-two-side-marked-loss-factorization.md), optimize the shorter side first. Skip the other if that maximum cannot improve the incumbent; otherwise read the other side until its own maximum is found or until it reaches the shorter side's maximum. The two attaining histories glue at the named mark. [Standalone JavaScript replay](https://github.com/eliottcassidy2000/math/blob/d85ad92fcda4e5a5f8b1cf8d755eea82b2fa2d5c/research/hadamard-gilbreath-unit-deficit-two-side-replay.js).

For uniformity in M use the [sharp position-wise bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md). At k steps below the apex each deviation is at most B_k=binom(k−1,floor((k−1)/2)); interior deviations are at most B_(k−1). For k≥3 adjacent parents cannot both be endpoints. The sum of two adjacent deviations and their child's is therefore at most B_k+2B_(k−1) (at most 3 for the first two rows). If M>B_n+2B_(n−1), the bits and signed errors at the nearest cap are unique. Same-bit parents give a child of bit zero, since their differences are at most B_n<M/2. Opposite-bit parents with a bit-zero child would make those three deviations sum to M, impossible. Consequently changing the common cap anywhere within the range preserves every bit, signed error, and difference equation, in both directions.

Attaining bases, directly checked also at the threshold caps:
- Depth 14: [M−20,20,4,M−1,M,0,0,M,M,0,0,0,1,4,12].
- Depth 15: [M−35,M−20,M−10,M−4,M−1,M,M,M,0,M,M,M,M−1,M−4,M−10,M−20].
- Depth 16: [M−70,M−35,M−15,M−5,M−1,M,M,M,M,0,0,0,0,1,5,15,35].
- Depth 17: [M−46,24,M−11,4,M−1,0,M,0,M,0,0,0,0,0,1,6,21,56].

An exact synthetic integer slice, not a result on actual primes or the prime-2 wall.
