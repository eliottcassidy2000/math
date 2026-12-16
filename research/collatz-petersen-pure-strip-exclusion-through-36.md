# No pure Petersen support bank through 36 wraps

Extend the [pure-support exclusion through 32](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) and [through 34](https://github.com/eliottcassidy2000/math/blob/2881092391c139e2660000452e1b6ff3c0bcf1f6/research/collatz-full-petersen-exclusion-through-34.md). This finite exclusion is for the actual named distance-12 rail at sufficiently large root orders and the exact fifteen pure edge supports, not for arbitrary class decoders or contaminated edges.

The same integer plane sweep now excludes the next two wrap caps. The counts are:

| cap | root-neighbor states | ordered rooted pair-overlap placements | full exact-support survivors |
|---:|---:|---:|---:|
| 33 | 84 | 372 | 0 |
| 34 | 92 | 1480 | 0 |
| 35 | 100 | 2056 | 0 |
| 36 | 106 | 2980 | 0 |

For replication use the original third-strip JavaScript, leave all helper functions untouched, and replace its final loop with the following. Reset its original cumulative variable `total` before each call; these are counts at each cap, not sums across caps.

```js
for(const [w,v_expected,k_expected] of [[33,84,372],[34,92,1480],
                                        [35,100,2056],[36,106,2980]]){
 total=0;
 out.length=0;
 const [v,k,checks]=go(w);
 if(v!==v_expected||k!==k_expected||checks.some(a=>a.some(Boolean)))
   throw Error(JSON.stringify([w,v,k,checks]));
 console.log(w,v,k);
}
```

The actual run tested the 297 rail at each cap. The 1227 rail has the identical exact-support obstruction by the source's involution (d_i\mapsto 12(a_i-b_i)-d_i): at fixed slope theta its strips are reflected and then translated by the common amount 12(theta−1). A positive-width support survives this map exactly when its source support does. The displayed replay also tests the reflected rail directly.

The exclusion allows arbitrary real products in the sweep, so it already rules out integer factorizations at these caps. It raises the first possible pure edge support to at least 37 wraps. It does not say 37 suffices, and does not contradict the separate three-read global vote, the small-cap raw class decoders, or the 33-wrap fourteen-pair-plus-triple bank.
