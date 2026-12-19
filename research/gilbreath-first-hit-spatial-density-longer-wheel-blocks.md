# Longer local wheel tests sharpen first-hot spatial densities

The [previous prime-wheel density bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/893c01ed6bad34b11c995572110ad4504ba0cefe/abstract-concepts/gilbreath-admissible-spatial-density-below-two-sevenths.md) prohibit several short inter-mark spacing patterns. Enforcing the independent first-hit condition at every intervening mark instead gives:

| Positive first-hot depth | Largest full gap | Number of consecutive mark spacings tested | Minimum sum, or proved lower bound for the sum | New global upper density |
|---:|---:|---:|---:|---:|
| 4 | 10 | 4 | 24 (attained on the local wheel) | 1/6 |
| 4 | 12 | 6 | 25 (attained on the local wheel) | 6/25 |
| 4 | 14 | 6 | 23 (attained on the local wheel) | 6/23 |
| 5 | 10 | 4 | at least 25 | 4/25 |
| 5 | 12 | 5 | 22 (attained on the local wheel) | 5/22 |

No limit on the **number** of long gaps is imposed. Density means an upper bound on the number of such first-hit columns in a finite bounded-gap prime interval, divided by its length in column indices, up to an additive O(1) count before dividing. These figures improve respectively 1/4, 4/15, 3/11, 4/15, 4/15. None is claimed attainable on long admissible tapes or actual primes.

## Counting and completeness

The [two local separation inequalities](littlewood-gilbreath-translated-first-hot-cone-span-42.md) give minimum mark spacing 3. Enumerate compositions of the candidate total distance with all parts at least 3. At each partial composition require the named columns to stay binary until the prescribed positive depth and become hot there. In parallel, generate all positive input half-gaps up to half the cap. Maintain each active triangle's right edge so its marked apex is checked immediately, and maintain independent residue occupancy at all odd primes up to the number of sites. A completed candidate is allowed exactly when these finite constraints hold. A shorter prefix passing the test is necessary, but we do not assume it is sufficient for later extensions.

To turn a minimum total S for k successive spacings into a density bound, partition the ordered first-hit columns' spacings into disjoint k-blocks, leaving fewer than k spacings at the end. Each complete block costs ≥S indices, so a length-N interval has at most (k/S)N+O(1) marks. Input primes at or below the few wheel primes affect only O(1) boundary sites. This is a bounded local prime result, not an estimate at the prime-2 wall.

## Exact replay

In the output of best, absence of a witness through the searched limit is recorded as limit+1 with an empty witness list. This is a lower bound only. The word search intentionally stops at one compatible word for each proposed spacing pattern, which is enough for the minimum-sum test.

```js
undefined
for(const [r,C,k,limit,want] of [[4,5,4,24,24],[4,6,6,25,25],[5,5,4,24,25],[5,6,5,23,22],[4,7,6,24,23]]){
 const z=best(r,C,k,limit);
 if(z[3]!==want)throw Error(JSON.stringify(z));
 console.log(z);
}
```
