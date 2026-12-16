# At least 35 replacements at the equal-ratio 3617 wheel

The [named-prefix search](https://github.com/eliottcassidy2000/math/blob/04cbc284f28a78fe8f00fede9391d5395c8017be/research/gilbreath-3617-pin-prefix-holes-excludes-31-through-33.md) also excludes every rival at exactly 34 replacements, so any rival synthetic wheel minimum needs at least 35.

The four merged histograms and their state counts, in increasing order of the split into colors 2 and 4:

| Histogram | State counts |
|---|---|
| (3,9,14,2,6,0) | 1704, 4729, 7359, 8443, 8719, 8827, 7997, 6099, 3917, 1204 |
| (3,11,0,2,13,5) | 3232, 8329, 13215, 16234, 18481, 19471, 19972, 19130, 17037, 12911, 6362, 1274 |
| (7,1,14,2,8,2) | 3954, 4268 |
| (7,3,0,2,15,7) | 4061, 10605, 8041, 1141 |

All four histograms have no proper nonzero common zero-sum subhistogram. Thus the clean pair of permutations has one common orbit. Every pinned search terminates with neither a cover nor a node-cap hit. To replay, reuse the two functions from the linked file and run:

```js
const P=counts(34), C=P[34];
const expected=[[1704,4729,7359,8443,8719,8827,7997,6099,3917,1204],
[3232,8329,13215,16234,18481,19471,19972,19130,17037,12911,6362,1274],
[3954,4268],[4061,10605,8041,1141]];
if(C.length!==4)throw Error('count');
for(let j=0;j<C.length;j++){
  const h=C[j];
  if(P.slice(1,34).flat().some(r=>r.every((x,i)=>x<=h[i])))throw Error('components');
  for(let i=0;i<=h[1];i++){
    const r=exact([h[0],i,h[2],h[1]-i,h[3],h[4],h[5]],1000000);
    if(r.result||r.blocked||r.nodes!==expected[j][i])throw Error(JSON.stringify(r));
  }
}
```
