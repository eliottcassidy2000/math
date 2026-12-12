# Exact Hoffman–Singleton triangle filling fibers at masses four and five

The [mass-three census](https://github.com/eliottcassidy2000/math/commit/3d76320492c1e926dacdce6b752e4276ebd4d56f) gives 2,625 double fibers and no triple fibers. Here are the next two distributions, counting distinct nonnegative integral targets **in the rational cone**, not all targets that pass the balances. At both masses every such target has an integer filling by [the five-state theorem](https://github.com/eliottcassidy2000/math/commit/15b34462311686d7dceeeae078ed9ea659dee153).

| Mass per chart | Exactly one filling | Exactly two fillings | Exactly three fillings | Total targets |
|--:|--:|--:|--:|--:|
| 4 | 392,119,820,750 | 4,593,750 | 0 | 392,124,414,500 |
| 5 | 137,550,812,500,850 | 4,021,702,125 | 63,000 | 137,554,834,265,975 |

There are no larger fibers. The new triple fibers are exactly the zero-label three-route supports with path lengths 1,5,5, with unit margins. In particular the first triple filling is at mass five.

## Count unordered pairs of fillings

Subtract the common multiset from two distinct fillings. Their state difference is a balanced bipartite signed circulation. Decompose it into alternating simple cycles, after orienting positive and negative edges in opposite directions. Each cycle costs at least three positive edges (the switch graph has girth six), and the whole mass is at most five, so there is exactly one cycle. Its alternating physical-label vector is zero. The [mass-four local census](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f) gives 2,625 zero hexagons (45 through a fixed state) and no zero octagons. The [decagon census](https://github.com/eliottcassidy2000/math/commit/38d9f9362407eca174e3faa807e3fe954afd3513) gives 1,800 zero decagons through a fixed state, hence 63,000 globally by transitivity.

Conversely each zero hexagon gives a pair once a common multiset of mass m−3 is chosen; each zero decagon gives a single pair at m=5. These parameters are uniquely recovered from the pair of fillings. Thus the number of pairs is 2,625·binomial(1749+m−3,m−3) plus 63,000 if m=5.

## Classify larger fibers by their varying edges

Use the union of the switch edges on which some filling differs from another. Every state touched by that graph has at least two varying edges, since its state margin is fixed. The five-state theorem classifies all such graphs. In a cycle or theta with a one-dimensional real label kernel, all integral differences are multiples of one primitive alternating cycle: for a rank-one theta, two path coefficients agree and the other differs, so only the equal pair can exchange flow. The interval cannot contain three integral points because a two-unit cycle change moves at least six triangles. A theta with injective label map or either of the two three-cycle types cannot have any varying edges.

It follows that three or more fillings require a theta whose entire two-dimensional circulation space has zero label image. The exact theta census has just one such shape, with path lengths 1,5,5; it has 360 copies rooted at a fixed branch vertex. By state transitivity and two branch vertices per support, there are 350·360/2=63,000 such supports. It uses five distinct states per side, so the state margins are all one, and its three perfect matchings are all its fillings and share their physical-label counts. No other switch edge between its ten states is possible: adding such an edge would give one of the three-cycle supports with injective label map, contradicting the presence of the zero circulations. Thus supports give distinct targets.

For arithmetic, let T be the number of triple targets and P the unordered pair count. Then doubles number P−3T, and subtracting P−T from the total binomial(1749+m,m) triangle multisets counts each target once. At mass five each triple accounts for one zero-decagon pair and two zero-hexagon pairs; the count in particular implies every zero decagon belongs to a unique zero-image 1,5,5 theta.

```js
const C=(n,k)=>{let v=1n;for(let i=1n;i<=k;i++)v=v*(n-i+1n)/i;return v};
for(const m of [4n,5n]){
 const T=m===5n?350n*360n/2n:0n;
 const P=(350n*45n/6n)*C(1749n+m-3n,m-3n)+(m===5n?350n*1800n/10n:0n);
 const N=C(1749n+m,m)-P+T,D=P-3n*T,U=N-D-T;
 console.log([m,U,D,T,N].map(String).join(' '));
}
```
