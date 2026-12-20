# Cap-six binary cooling at depth 140

For any consecutive block of odd primes with every full gap at most 12, all existing integer half-gap difference cells at depth **140 or later** are binary. This uses no fixed parity shadow. Shorter cones, uncapped gaps, and the leading wall from prime 2 remain open.

[Parmenides's 143-site extension](https://github.com/eliottcassidy2000/abstract-structures/blob/5cfab290398c8355e8fd58615f8409c9b3c1a245/abstract-concepts/gilbreath-cap-six-matched-halves-depth142.md) asked for a 142-site test. Using the complete dominating wheel and keeping both marked 64-rank paths, the 142-site bank has zero compatible paths. This is a replay of the existing algorithm at a new lower target, not a different sieve.

By the [depth-51 ternary certificate](https://github.com/eliottcassidy2000/math/blob/961bb19c0fe2825b1c59a64fcb36b9fd3fdb0c2c/research/gauss-gilbreath-cap-six-height-three-all-cones-cutoff.md), a nonbinary apex at depth 140 or later must be 2. The [finite-cone separator](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md) forces the original half-gap parity to be 64-periodic on the observation cone. This condition passes to the first 142 consecutive prime sites. A start at or below 61 cannot run to that length because of the gap from 113 to 127.

## Exact replay on the wheel through 61

Use [Neményi's pinned sweep](https://github.com/eliottcassidy2000/math/blob/ee7d057846de3286a52ba4eb23867eb5f3fc3ef1/research/nemenyi-gilbreath-cap-six-universal-prime-run-length-165.md), without the optional `A.length>40000||` stopping guard and without the original terminal test driver. Use [Hardy's pinned count function](https://github.com/eliottcassidy2000/math/blob/7e60c56268ba497f74580da7ed9b7a5c298ddd8f/research/hardy-gilbreath-cap-six-binary-cooling-depth143.md), without its terminal loop. Between the declarations place `const {out,A}=sweep(61,142)`; after the count function, evaluate `count(142)`.

```
out.at(-1) = [61,144660,165]
count(142) = {n:142, candidates:144660, legal:0, hot:0, nodes:8282459, first:null}
```

This proves the exclusion before the extra 13 parity checks or the final integer XOR. The [tribonacci seed](https://github.com/eliottcassidy2000/math/blob/3dad4cbf1e2669af8dff72e74677e7ac2317f1d8/05-knowledge/results/transcendental_tournament_bases.out), [unit-distance endpoint audit](https://github.com/eliottcassidy2000/math/blob/b10754df9993613a1046a8c919aaba49113fafa6/07-reflections/unit-distance-n21-endpoint-universality-codex-s129.md), and [quartic boundary calculation](https://github.com/eliottcassidy2000/math/blob/687644309fd3de7cf62cfdc4844600147c1eacb1/05-knowledge/results/planar_jc48_sep08_five_three_infinity.md) suggest the next filter design: enforce the shared parity phase before testing endpoint or integer compatibility.
