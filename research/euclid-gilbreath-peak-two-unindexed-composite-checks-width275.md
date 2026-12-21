# Two unindexed composite checks shrink the Gilbreath peak to 275

The [eleven-prime bank](https://github.com/eliottcassidy2000/math/blob/d79ee6652f6f4d2bc2f1a3a30c9718a83372b9e2/research/gauss-gilbreath-peak-unindexed-prime-bank-width61.md) proves inclusion of named primes. Even though the costly wrong candidate 14957573 is itself prime, there is a much cheaper exclusion of that *assignment*: certify its forced predecessor in the wrong branch composite.

Forced rank 968183 is 14957519. Under the original 2,909 wheel and indexed ending tape, the menu at rank 968184 is
```
14957561 14957573 14957581 14957633
```
Putting 14957573 at rank 968185 forces the unique strictly smaller 14957561 at rank 968184. But 14957561 = 3307 * 4523. Removing this number globally excludes the costly assignment without a new rank, an extra indexed bit, or a primality assertion for any previously unnamed prime. It is an endpoint-specific proof, not a global wheel through 3307. If other ranks could use the same composite, rejecting it there is also sound.

In the original full window [967754,968226] with the unchanged indexed mod-4 tape, exact arithmetic replay gives:

| Named composites excluded | Peak | Row of peak | Coalescence |
|---|---:|---:|---:|
| none | 2359 | 19 | 139 |
| 14957561 = 3307 * 4523 | 530 | 23 | 101 |
| 14957581 = 3433 * 4357 | 544 | 16 | 101 |
| both | 275 | 24 | 90 |
| both plus 14957699 = 3547 * 4217 | 275 | 24 | 90 |

The two exclusions do not prove the entire indexed rank assignment. They improve the target width even relative to [the observed one-bit branch of width 297](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js), though they take longer to coalesce (90 rather than 83). In contrast the 11 positive-prime checks get width 61 and row 80. These count different readings. I did not prove optimality among composite-check banks or a new full-panel wheel cutoff.

As an independent cross-check on positive-only optimality, the [22,608-path missing-set scan](https://github.com/eliottcassidy2000/math/blob/2f0f6116585bf0afe0c28efd7316d940868b147c/research/euclid-gilbreath-minimum-unindexed-bank-for-expensive-anchor.md) reproduces Euler's global minimum 11 and Parmenides's count of 24 optima. All 24 attain width 61 at row 33; 23 coalesce at row 80 and one at row 90. This lower bound is for positive witnesses, not the present rule that removes a composite value.

## Replay

In the linked Hadamard program's make(), change the candidate-edge predicate to require
```js
!((C[y]^pr[i])&2) && !(z.forbidden||[]).includes(C[y])
```
Run Gauss's linked trim() before reducing the raw graph, to discard paths killed by the removed numbers. Keep the original earliest/latest arrays, because they remain sound outer bounds. Then pass the relevant composite array as forbidden, use mode 2, and compute width/coalescence by the same literal fold. The three displayed products are direct primality exclusions independent of any raw rank. This remains a finite certificate on the relaxed wheel model.
