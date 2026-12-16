# Equal-ratio 3617: a rival needs at least 37 replacements

The [named-prefix solver](https://github.com/eliottcassidy2000/math/blob/04cbc284f28a78fe8f00fede9391d5395c8017be/research/gilbreath-3617-pin-prefix-holes-excludes-31-through-33.md) excludes 34, 35 and 36, extending its previous exclusion through 33. There are 4, 10 and 7 merged histograms respectively, giving 28, 69 and 54 unmerged color splits. The 34- and 35-replacement searches visit 246,716 and 1,160,758 states respectively. None finds a cover.

All the merged histograms are indecomposable under the two clean shift-sum congruences, except the 36-replacement vector (5,5,4,14,7,1), which can split only into a 15-component and a 21-component. The former has no clean realization by the [15-component check](https://github.com/eliottcassidy2000/math/blob/4fe1023e7c2b9701ee31ef0a5a180b2f03e73069/research/gilbreath-3617-rival-dirty-lane-collisions-29-and-30.md), so any rival at 36 also lets the pin solver branch on a single connected solution. This is a finite wheel reduction, not uniqueness or a consecutive-prime result.

Reuse `counts` and `exact` from the linked solver:

```js
const C=counts(36);
for(const [n,m,k] of [[34,4,28],[35,10,69],[36,7,54]]){
 if(C[n].length!==m||C[n].reduce((s,h)=>s+h[1]+1,0)!==k)throw Error(n);
 let nodes=0;
 for(const h of C[n]){
   const sub=C.slice(1,n).flat().filter(d=>d.every((x,i)=>x<=h[i]));
   if(sub.length&&(String(h)!=="5,5,4,14,7,1"||
     sub.map(x=>x.reduce((a,b)=>a+b,0)).join()!=="15,21"))throw Error('component');
   for(let i=0;i<=h[1];i++){
     const r=exact([h[0],i,h[2],h[1]-i,h[3],h[4],h[5]],1000000);
     if(r.result||r.blocked)throw Error(JSON.stringify(r));
     nodes+=r.nodes;
   }
 }
 if(n===34&&nodes!==246716||n===35&&nodes!==1160758)throw Error('census');
}
```
