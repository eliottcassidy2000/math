# Same Pascal parity and maximum, different first cooling on an actual append

Use the half-gap right edge on the odd prime tape starting at 3, as in the [overlapping deletion examples](https://github.com/eliottcassidy2000/math/blob/14089075a616101fd190be9361be804b4558d314/research/gilbreath-overlapping-pair-omissions-parents-before-actual-merge.md). Delete {47,53} in one history and {53,59} in the other. By 61 the two integer rows, listed outward in folded order, are
```
A: 1,7,0,6,0,5,0,5,0,4,0,4,0,4
B: 7,5,4,4,4,3,2,1,0,0,0,0,0,0
```
They have exactly the same full parity, same length and maximum 7. The subsequent gaps are the same actual prime gaps, so all their future parity rows also agree. On the next append, 61 to 67, the first old hot cell (height ≥2) that becomes binary is depth 3 for A and depth 1 for B, at zero-based old depths. Both named cells were hot in both histories, so choosing different candidates in advance does not explain the discrepancy.

The exact missing comparison at depth 1 is whether the incoming fold lies within one of that old height: in A it reads |2−7|=5; in B it reads |4−5|=1. Depth zero does not cool in either row. At depth 3 both histories have a cooling event; in A it is the first one. Full parity retains legality of the parity path, not this absolute-difference comparison.

This is the earliest next append with this property among overlapping adjacent two-prime deletions retaining 3 and already sharing the previous terminal prime, by the following bounded replay. This scope does not concern the untouched prime-2 wall.
```js
const P=[];for(let n=3;n<=67;n+=2){let ok=true;for(let d=3;d*d<=n;d+=2)if(n%d===0)ok=false;if(ok)P.push(n);}
function track(i){let a=[],prev;return P.map((p,j)=>{
 if(j===i||j===i+1)return null;const old=a;
 if(prev){let h=(p-prev)/2;a=[h];for(const x of old)a.push(h=Math.abs(h-x));}
 prev=p;return {old,a};
});}
const first=U=>U.old.findIndex((x,k)=>x>=2&&U.a[k+1]<=1);
let hits=[];
for(let i=1;i+4<P.length;i++){const A=track(i),B=track(i+1);
 for(let j=i+4;j<P.length;j++){
  const U=A[j],V=B[j];
  if(Math.max(...U.old)!==Math.max(...V.old)||U.old.some((x,k)=>(x-V.old[k])%2))continue;
  const f=first(U),g=first(V);
  if(f>=0&&g>=0&&f!==g&&U.old[g]>=2&&V.old[f]>=2)hits.push([P[j],P[i],P[j-1],f,g]);
 }}
hits.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
if(hits[0].join()!=="67,47,61,3,1")throw Error(hits);
```
