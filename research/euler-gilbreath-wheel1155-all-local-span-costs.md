# The complete local-span price ladder (cutoffs 1 through 39)

Following the [sharp span-39 theorem](https://github.com/eliottcassidy2000/math/blob/764ca45b7fec9c3d5d28959530d7de6b22d2fe87/research/gilbreath-wheel1155-span39-optimal-length-plateau-polynomial.md), use the same local max-product compiler in the fixed fourth-row frame 527→622, span625. Here is the exact maximum multiplicity and the complete set of raw-gap lengths attaining it for **every local cutoff up to 39**. Every displayed length interval is consecutive, including both endpoints.

| Maximum local span | Maximum multiplicity | All maximizing lengths |
|---:|---:|---:|
| 1–4 | no path | none |
| 5 | 1 | 159–261 |
| 6–11 | 8 | 165–258 |
| 12 | 32,768 | 165–227 |
| 13–14 | 65,536 | 166–223 |
| 15 | 1,990,656 | 169–219 |
| 16–17 | 1,990,656 | 168–219 |
| 18–20 | 84,934,656 | 173–211 |
| 21–27 | 150,994,944 | 173–208 |
| 28–38 | 226,492,416 | 173–204 |
| 39 | 339,738,624 | 173–200 |

Thus 39 is only the final jump. The largest multiplicative jump is at 12, from 8 to 32,768. The second is at 18, a factor 128/3. Increasing cutoff from 15 to 16 does not raise the count, but it restores length 168. From cutoff 18 onward the minimum maximizing length is already 173 and the upper end contracts 211→208→204→200 as the achievable ambiguity rises.

## Exact replay patch

In the linked span-39 replay use its code through `function optimize(K)`, stopping before `const a=optimize(38)`. Optionally memoize `edges(i,L)` by the pair (i,L) across runs; this changes no result because its return map is read-only. Append:
```js
const expected=[
 [1,4,"0",0,0],[5,5,"1",159,261],[6,11,"8",165,258],
 [12,12,"32768",165,227],[13,14,"65536",166,223],[15,15,"1990656",169,219],
 [16,17,"1990656",168,219],[18,20,"84934656",173,211],[21,27,"150994944",173,208],
 [28,38,"226492416",173,204],[39,39,"339738624",173,200]
];
for(let [a,b,v,l,h] of expected)for(let K=a;K<=b;K++){
 const r=optimize(K);
 const want=v==="0"?"":Array.from({length:h-l+1},(_,i)=>l+i).join();
 if(r.best.toString()!==v||r.L.join()!==want)throw Error("cutoff "+K);
}
```
The exact transfer still retains the same physical span and four-entry boundary state. These are optima for the local-gluing model at each cutoff, not for arbitrary observations of a truncated span or for consecutive primes.
