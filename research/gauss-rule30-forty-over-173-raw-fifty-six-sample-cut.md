# The 40/173 Rule 30 rate witness has a raw 56-sample cut

The [40/173 rate-graph certificate](https://github.com/eliottcassidy2000/math/blob/15cc323a99a485652e43174018040d81f22f303e/research/rule30-width26-time-share-forty-over-173.md) is sharp only in the product; its equality word is not even a legal finite width-26 block. Start all states at width 24, impose its first 24 marked samples, and lift the 2,876 surviving states in all four ways to width 26. Testing the remaining samples with an unrestricted exterior gives:

| Strip | First empty sample in the lifted scan | Last eight retained counts |
|---|---:|---|
| 25 | 117 | 3374, 4026, 4772, 1692, 1905, 2128, 2413, 0 |
| 26 | 56 | 496, 572, 664, 758, 849, 979, 1136, 0 |

Consequently the following 19-gap factor is forbidden at width 26:
```
11111341111341111341
```
It consumes 55 sample intervals, or 56 samples with the two endpoint marks. No periodic start or exterior assumption is used; the first 24 observations are checked in a relaxation, so nonemptiness before sample 56 is not a sharpness claim. A useful next step is to insert this factor into the 10,562-state product; the new optimum is not evaluated here.

## Replay

Use the standalone `hybrid` from [Hadamard's raw cut](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md); substitute the following checks for the last two lines:

```js
const w="111113411113411113411341113414111341413411341113414111341";
const a=hybrid(25,w,0,24,117), b=hybrid(26,w,0,24,56);
if(a.n!==117||a.C[0]!==5752||a.C.slice(-8).join()!=="3374,4026,4772,1692,1905,2128,2413,0")
  throw Error("width 25");
if(b.n!==56||b.C[0]!==11504||b.C.slice(-8).join()!=="496,572,664,758,849,979,1136,0")
  throw Error("width 26");
const p="11111341111341111341", bits=x=>[...x].map(g=>"1"+"0".repeat(+g)).join("");
if(bits(p).length!==55||bits(w).slice(0,56)!==bits(p)+"1") throw Error("cut");
```

This concerns right strips with an alternating prescribed center, not a proof that the single-impulse Rule 30 center cannot alternate.
