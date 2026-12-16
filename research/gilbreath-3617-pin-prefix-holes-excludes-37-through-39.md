# Equal-ratio 3617: the rival replacement lower bound reaches 40

Extend the [37 lower bound](https://github.com/eliottcassidy2000/math/blob/785f188b951c9f89b5b2b8ea1b911e38a0297ae1/research/gilbreath-3617-pin-prefix-holes-excludes-35-and-36.md). There is one merged histogram at 37, two at 38, and none at 39. At 37 the only possible disconnected split is 15+22. At 38 the first histogram is indecomposable, and the second only admits 15+23. The 15-step component is already impossible in the clean pair of lanes, so both sizes reduce to the pinned solver. Six splits at 37 and ten at 38 fail. This excludes rival exact minima with fewer than 40 replacements at the equal-ratio wheel; it is not a consecutive-prime theorem.

Reuse `counts` and `exact` from the [named-prefix solver](https://github.com/eliottcassidy2000/math/blob/04cbc284f28a78fe8f00fede9391d5395c8017be/research/gilbreath-3617-pin-prefix-holes-excludes-31-through-33.md):

```js
const C=counts(39);
if(C[39].length)throw Error('39');
const states=[[[26215,102769,169079,164467,90610,20300]],
 [[1077,2668,2055,552],[17122,59975,95951,98682,66272,20805]]];
for(let n=37;n<=38;n++){
 if(C[n].length!==n-36)throw Error(n);
 for(const [j,h] of C[n].entries()){
   const s=C.slice(1,n).flat().filter(d=>d.every((x,i)=>x<=h[i]));
   if(String(s.map(x=>x.reduce((a,b)=>a+b)))!==(n===37?'15,22':j===0?'':'15,23'))throw Error('split');
   for(let i=0;i<=h[1];i++){
     const r=exact([h[0],i,h[2],h[1]-i,h[3],h[4],h[5]],1000000);
     if(r.result||r.blocked||r.nodes!==states[n-37][j][i])throw Error(JSON.stringify(r));
   }
 }
}
```
