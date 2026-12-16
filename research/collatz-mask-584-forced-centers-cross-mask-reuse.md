# How much the 72 forced centers buy in a distance-192 bank

The [moving-root distance-192 bank](https://github.com/eliottcassidy2000/math/blob/2007ea76a8ce6c044f55590280393279906ba28f/research/ramanujan_collatz_mask_584_replenished_exact_192.md) needs all 72 products of mask 584. Impose one ordinary CRT prime condition for each of those 72 affine centers. For the particular optimal **888-read bank made from 24 copies of the 37-read increment**, those conditions already cover **287 products on plus, 288 on minus**, including the 72 forced products. This is the maximum available to that multiset without adding center conditions, in the model with primes outside the finite exceptional set below. Of the 72 centers, **50** can serve a second mask. A greedy allocation finishes the whole bank with 347 additional conditions on either rail; independently, at least 159 additional conditions are necessary for this multiset. The bounds do not optimize over all distance-192 codes.

The already forced center family contains no products of mask 72 or 128, even though 72 shares the same limiting slope with 584. At the other extreme, all demands of masks 1, 2, 8, 520 and 584 can be met using just the forced centers. Exact reusable counts for some of the scarce rows are:

| Mask | Demand | Products at forced centers, plus / minus |
| ---: | ---: | ---: |
| 3 | 48 | 1 / 1 |
| 5 | 72 | 1 / 1 |
| 36 | 96 | 12 / 12 |
| 386 | 96 | 8 / 8 |
| 48 | 72 | 1 / 1 |
| 72 | 24 | 0 / 0 |
| 128 | 24 | 0 / 0 |
| 520 | 24 | 72 / 72 |
| 768 | 72 | 48 / 48 |

## Exact grouping, and what a shared prime certifies

Write a product as P(M)=θM+β with θ positive rational. Its center is β/θ; at one reference root, equality of centers is equivalent to equality of P(M)/θ. In the code θ has the integer numerator n over 242, so the reduced fraction P/n is an exact grouping key. A prime condition on one product then enforces every same-center product after excluding primes dividing the fixed numerators or denominators of the slope ratios. Conversely a prime shared by distinct normalized centers would divide the nonzero numerator of their difference. Those exceptional primes form a finite set over this finite palette. Work outside it, as well as outside primes dividing the old root progression modulus, to get the exact center-sharing model.

All nonzero support intervals are bounded intervals of a common slope on their slice. Their integer products and affine centers transport on the admissible root progression: individual endpoints are integers, and the separation of distinct slope intervals already holds at the two reference roots. The replay groups every valid integer product on each actual rail, not just the cells that happened to factor at the reference root. Assigning distinct suitable primes to selected groups by CRT factors every selected product on infinitely many roots. By choosing those fixed primes sufficiently large, the products fit the desired positive fraction of the minimum order; this does not claim square-root aperture.

The exact number of useful products already covered is the sum of the per-mask minima of stock and demand: masks classify disjoint product sets, and a prime condition does not cap how many distinct products in its center may be selected. For the lower bound on additional conditions, there remain **71 mask-5 products and 88 mask-386 products** to choose on each rail. No unseeded center contains more than one product from these two masks combined. The replay then constructs a second-stage cover by maximizing the current marginal number of needed products per center, updating each capped demand after the chosen center. It stops after 347 new centers.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];

function census(neg){
 const M=neg?(1536*242*2000-373421865-12):373421865;
 const O=Z.map(([a,b,d])=>(a*M+(neg?12*(a-b)-d:d))/b);
 const G=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++)for(let P=j*O[i];P<j*(O[i]+12)&&P<31*M;P++){
 const v=G.get(P)??[0,j*Z[i][0]*242/Z[i][1]];
 if(v[1]!==j*Z[i][0]*242/Z[i][1])throw Error("slopes");
 v[0]|=1<<i;G.set(P,v);
 }
 const B=new Map([...G].filter(([P,[a,k]])=>a===584).map(([P])=>[P,[]]));
 for(const [P,[a,n]] of G){if(a===584)continue;
 const t=P*4752/n;if(!Number.isInteger(t)||!B.has(t))continue;
 B.get(t).push([a,n,P]);
 }
 return [M,O,[...B].filter(x=>x[1].length),G,B];
}
const W=new Map([[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]].map(([a,n])=>[a,n*24]));
function cover(neg){
 const [M,O,B,G,anchor]=census(neg),d=new Map(W), R=new Map();
 for(const [P] of anchor)d.set(584,(d.get(584)??0)-1);
 for(const [P,v] of B)for(const [a] of v)if(d.has(a)&&d.get(a)>0)d.set(a,d.get(a)-1);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(const [P,[a,n]] of G){
   if(!d.has(a)||d.get(a)===0||(P*4752%n===0&&anchor.has(P*4752/n)))continue;
   const h=gcd(P,n),key=[P/h,n/h].join("/");
   if(!R.has(key))R.set(key,new Map());
   const V=R.get(key);V.set(a,(V.get(a)??0)+1);
 }
 const ret=[],M0=new Map(d);
 for(const C of R.values())if((C.get(5)??0)+(C.get(386)??0)>1)throw Error('center packing');
 for(const [a,v] of M0)if(!v)M0.delete(a);
 while([...d.values()].some(x=>x>0)){
 let best=0,key=null;
 for(const [K,C] of R){
  const v=[...C].reduce((z,[a,n])=>z+Math.min(n,d.get(a)),0);
  if(v>best){best=v;key=K;}
 }
 if(!key)throw Error("no cover");
 const C=R.get(key);for(const [a,n] of C)d.set(a,Math.max(0,d.get(a)-n));
 ret.push([key,[...C]]);R.delete(key);
 }
 return [M,[...M0],ret];
}
for(const rail of [false,true]){
 const [M,O,B,G,anchors]=census(rail);
 if(anchors.size!==72||B.length!==50||O.some(x=>x%1536!==(rail?1227:297)))throw Error("roots or anchors");
 const [root,d,chosen]=cover(rail);
 const total=888-d.reduce((s,[a,n])=>s+n,0);
 if(total!==(rail?288:287)||chosen.length!==347||
    d.find(([a])=>a===5)[1]!==71||d.find(([a])=>a===386)[1]!==88)
   throw Error("center reuse");
}
```
