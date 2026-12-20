# Small cap holes and the depth-14 next-to-top prime wheel

These are two separate endpoint tests on absolute-difference cones. An integer cap score measures the smaller endpoint distance to the two caps, not the height of the apex.

## Unit deficit at every integer cap through depth 14

Let the base be in `[0,M]` and the apex be `M-1`. Extending [Euler's all-cap depth-nine check](https://github.com/eliottcassidy2000/math/blob/592756230ea1e5a56fcec337d65f8b968a596983/research/euler-gilbreath-unit-deficit-depth-nine-all-caps.md), the exact answer at depths 10–14 is `min(A,floor(M/2))` with the following exceptions:

| Depth | A | Exceptions (cap, exact score) |
|---|---:|---|
| 10 | 4 | none |
| 11 | 4 | none |
| 12 | 5 | (10,4) |
| 13 | 8 | (10,4), (14,6) |
| 14 | 12 | (18,8), (22,10) |

For depths 10 and 11 the [integer flank replay](https://github.com/eliottcassidy2000/math/blob/fe389df29ef3612a87b9ab1fbc8404c7fe98b5d5/research/nemenyi-gilbreath-marked-loss-independent-flank-exact-replay.md) checks caps 1 through 267 and 505 respectively, and stable-cap transport covers the rest.

For depths 12, 13 and 14, the same replay checks all caps below 11, 56 and 56, respectively. Above those cutoffs, these fixed symbolic witnesses attain `A`:
```
12: 6,3,1,M,M,M,M,0,0,M,M,1,5
13: M-40,16,M-5,1,M,0,M,0,M,0,0,1,3,8
14: M-20,20,4,M-1,M,0,0,M,M,0,0,0,1,4,12
```
For verification, take adjacent affine differences, making the slope nonnegative (and the constant nonnegative in a slope-zero difference). Then verify that every nonconstant signed difference is already nonnegative at the cutoff. Each resulting apex is exactly `M-1`.

The [symbolic cap-interval replay](https://github.com/eliottcassidy2000/math/blob/75cd04b2fae5af88499486ac57f24754e75dcd6c/research/gilbreath-depth-nine-small-deficits-affine-cap-census.md) supplies the uniform upper bound: set its side target to `A+1` and the initial lower cap to twice that target, and call with deficit 1. The resulting (turn/tape plans, side calls, forbidden joins) are (26611,26996,0), (57330,57727,0) and (122865,123372,0), respectively. The coefficient inequalities for `0<=aM+b<=M` are exact integer interval tests. Thus the misses at caps 10, 14, 18 and 22 are genuine, not failures of a convenient witness.

## Depth fourteen with the full prime wheel

Now use a **positive** half-gap tape capped by `H`, apex `H-2`, and measure endpoint distances to `{0,H}`. Allow `H` to vary over the stable-cap range `H>=3566`. Impose that the 16 prime positions (including both ends of the tape) are admissible at every prime. The exact best score is **6**, extending [Littlewood's depths 9–12](https://github.com/eliottcassidy2000/math/blob/970647601b4dd4b8727cb143c723833719e9ef9d/research/littlewood-gilbreath-prime-wheel-balanced-unit-loss-flanks.md) and [Hadamard's depth 13](https://github.com/eliottcassidy2000/math/blob/1de80c2ce3500c01203315fc362706c20e51a673/research/hadamard-gilbreath-unit-deficit-prime-admissible-depth-thirteen.md). The attaining tape is a [cycle walk](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md) at `H=3668`:
```
H-6,H-5,H-4,H-3,H-2,H-1,H,1,H,1,2,3,4,5,6
```
The walk has three crossings of the named seam (the initial isolated excursion makes two of them). Direct differences give apex 3666. For the five relevant odd primes 3,5,7,11,13, legal residues of the starting prime are respectively 1,4,4,8,3; take an odd start. The stable cap is only needed for the universal upper replay.

Exact replay: in Littlewood's linked `solve`, retain the same reference cap and mask code, and replace the final assertion by `if (solve(14)!==6) throw Error("depth 14");`. The prime list there already contains every odd prime at most 16. The upper test permits **every** cap residue class, not just 3668's. An optimization used here is to enumerate the shorter flank first and to prune a last-row branch as soon as its mod-3 mask loses all nine possible pairs (cap phase, common anchor phase). Specifically, initialize the offset to zero on the left and to the marked gap on the right, then update each of its three cap-phase offsets by the signed affine gap as each exterior site is placed. Once a pair is ruled out, adding more positions cannot restore it. This is only a monotone pruning of the unoptimized exact replay.

## Actual maximum versus ambient cap

If a positive mod-3 admissible tape has apex `H-2` at depth at least two, but never uses `H`, its actual maximum must be `K=H-1`: otherwise its first differences are at most `H-3`. The [top-height alphabet lemma](https://github.com/eliottcassidy2000/math/blob/670a0b949f3349381c434e275497e04e27be96fa/research/littlewood-gilbreath-top-height-lucas-wheel-transfer.md) forces all base gaps to be 1 or K. If `K=1 mod 3`, two successive gaps already exhaust the wheel. If `K=2 mod 3`, the two letters must alternate and then their constant first differences disappear at depth two. The only possible cap class for a nonattaining tape is therefore `H=1 mod 3` with `K=0 mod 3`; it has exactly one gap 1, the rest K. Its endpoint score relative to the ambient cap H is 1. In particular the [ambient-cap cutoffs](https://github.com/eliottcassidy2000/abstract-structures/blob/efaeb2351b5bb7196ba4144b670178dc0a7283f2/abstract-concepts/gilbreath-unit-loss-mod15-permanent-early-cutoff.md) and the attained-cap mod-3 exclusion are consistent: the surviving ambient words are top-height words at a cap one smaller.

The wheel result supplies a necessary restriction on consecutive primes above 13, not a realization on primes. None of these finite-depth results proves the prime-2 wall.
