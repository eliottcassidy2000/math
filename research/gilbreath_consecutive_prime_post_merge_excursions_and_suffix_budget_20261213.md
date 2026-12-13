# Genuine prime post-merge excursions and a uniform finite suffix test

[The marked prime-subsequence example](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md) shows that eventual agreement of lifts is not enough. We find that the post-merge jump itself **does occur for actual consecutive primes** anchored at 3, often. What remains is recovery before the apex, not prohibition of all jumps.

For one prefix, keep the previous right-edge diagonal as the driver, and follow the whole terminal parity shelf from g mod 2 through g, where g is the new half-gap. Every image under x↦|x−d| is again a same-parity interval (adjacent values change by at most two). Endpoints are therefore exact. A nontrivial shelf can only collapse from two consecutive heights of its parity; the common value is 1. This is the marked equalizer, not a height invariance guarantee.

## Actual prime example and census

The first post-merge excursion after a **nontrivial** shelf collapse, among consecutive-prime prefixes starting from 3, occurs at the terminal gap 131→137. Half-gap 3 gives shelf {1,3}; the first driver 2 merges it to 1, and the next driver 5 jumps to 4. The first nine common heights including the merge height are
```
1,4,4,0,0,4,4,1,0
```
and the terminal height is 1. No prime is omitted.

Sieve through 120,000, take the consecutive odd-prime tape from 3, and stream all 11,299 terminal-gap prefixes. Every sampled shelf merges (1,424 are initially singletons); every sampled apex is binary. Of 9,875 genuinely nontrivial mergers, **5,060** go above 1 again before the deadline. The largest observed post-merge height is **26** at 89,783→89,797 (merge at tick 3, first jump at tick 5, apex 0).

## A weaker arithmetic target than stable binary continuation

If the drivers after a merger are already binary the common section remains binary. Otherwise let H be the largest driver after the merge, and W the number of ones strictly after the **last** driver at least two. At that last hot tick the common height is at most H: it starts at a binary value and each absolute difference is at most the larger of its two inputs. In the remaining binary suffix, every 1 decreases a height above one by one, and height at most one is stable. Thus
```
W ≥ H−1
```
is sufficient without measuring the common height at the last hot tick. If the shelf was initially a singleton, start the same test at tick zero. This is the worst-case suffix version of [Hadamard's exact last-height deadline](https://github.com/eliottcassidy2000/math/blob/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md). As a bounded-height assertion it is sharp (entrance H followed by H−2 ones stays at 2); it need not be necessary on the prime tape.

Of the 11,299 prefixes, 7,659 have at least one hot tick after merger or after the initial singleton. **Every one** satisfies W≥H−1. This is an exact finite sufficient test, not a proof of a uniform arithmetic bound. It separates the dynamical implication from two still-open obligations: prove anchored merger by the deadline, and control the placement of the last hot driver relative to the supply of later ones. It does not attribute a repair to any skipped prime.

## Replay

Sieve; for each half-gap g replace the existing right-edge vector d by e with e_0=g, e_(j+1)=|e_j−d_j|, j=0,…,len(d)−1. In the same loop start shelf endpoints at (g mod 2,g). Its new upper endpoint is max(|l−d_j|,|h−d_j|); new lower endpoint is the smaller endpoint distance if d_j is outside [l,h], and (l−d_j) mod 2 otherwise. Record the first shelf singleton. After this tick, reset the suffix-one count to zero at each driver ≥2, update the maximum hot driver, and increment the suffix count at a driver of height one. Update the newly constructed right edge only after finishing the prefix. This uses two linear arrays and does not infer the empirical result from a parity-only recurrence.
