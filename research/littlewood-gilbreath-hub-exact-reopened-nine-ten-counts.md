# Exact reopened hub counts at nine and ten returns

Extend the [decision diagram at eight](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md) and [explicit witnesses at nine and ten](https://github.com/eliottcassidy2000/math/blob/614e70847ffc6ee40421b4c46546fd664b4c7ec3/research/heraclitus-gilbreath-hub-admissibility-reopens-at-eight.md). Select each depth's bank afresh by individual permissiveness, and pair each word's equal advance 60060 with its exact phase set.

| Returns | Individually permissive new primes through 180m+1 | Exact full-bank survivor count |
|---:|---:|---:|
| 8 | 173 | 2,436,627,360,422 |
| 9 | 198 | **6,151,258,763,816** |
| 10 | 218 | **493,196,637,016** |

Ten has more possible words than nine in the unfiltered alphabet, yet its actual survivor count is more than twelve times smaller. This is another reminder that depth-specific banks are not nested languages. A change in count in an intersection order means a sufficient test, not necessarily an indispensable prime.

## Reproduce and check

Use the same named O array and the reduced decision diagram in the first cited note. For every prime the phase constraint is an OR of legal rectangular boxes on the binary/ternary block coordinates, each box having one coherent start phase across all m returns. Canonical node reduction merges equivalent suffix tests. Intersect the prime diagrams and count words by summing children, multiplying by the available alphabet sizes at skipped coordinates. The last reductions for 9 and 10, in the replay's order, are:

```
m=9 : 431 → 6,210,872,770,608; 433 → 6,151,275,618,728; 449 → 6,151,258,763,816
m=10: 431 →   519,296,723,200; 433 →   494,116,701,952; 449 →   493,196,637,016
```

In that note replace the final test loop by:
```js
for(const [m,all,val,nodeCount] of [
 [9,198,"6151258763816",739759],
 [10,218,"493196637016",268028],
]){
 const z=solve(m);
 if(z.val!==val || z.all!==all || z.nodes!==nodeCount)throw Error("depth "+m);
}
```

The earlier replay's count and phase factorization use exact integers. These are full-bank wheel counts (primes above the endpoint-count cutoff are automatic), not consecutive-prime runs and not a statement about the leading Gilbreath boundary.
