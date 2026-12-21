# Joint primitive pricing with exact arity tiers

[Hardy's width-21 law](https://github.com/eliottcassidy2000/math/blob/6f7abe19a7e86fe442ab825fb86f2af320be05a8/research/hardy-gilbreath-wheel1155-span21-forced-two-placements.md) and [Littlewood's six-interval law](https://github.com/eliottcassidy2000/math/blob/474f823ce0d61b02949310a609fac9deeb68e41b/research/littlewood-gilbreath-wheel1155-compulsory-seams-and-six-site-prices.md) are compatible even when all tested windows are priced jointly, and even after pricing the **binary, ternary and quaternary** shape types separately at 277–295.

Use the fixed 527→622 frame and fourth-row primitive compiler. For every cutoff 21–39 the exact optimum is 31,850,496 times the product of the active factors below. The prices are arbitrary nonnegative numbers substituted for the marked multiplicities.

| Window | Mark to price | Factor |
|---|---|---|
| 172–190 | four-way | max(1,p/6) |
| 277–295 | price each of its 2-,3-,4-way tiers | **max(1,p2/2,p3/2,p4/2)** |
| 382–400 | four-way | max(1,p/3) |
| 235–256 | four-way | max(1,p/3) |
| 340–361 | four-way | max(1,p/3) |
| 445–466 | four-way | max(1,p/6) |
| 492–520 | three-way; active from cutoff 28 | max(1,p/2) |
| 112–151 | three-way; active from cutoff 39 | max(1,p/2) |

All unpriced marked edges keep their ordinary weights; inactive factors are one. No joint interaction survives *between* these windows. At 277–295 there is one genuine exclusion: an optimal packing can choose only one arity tier. Every tier has exactly the same **continuation-adjusted** unit coefficient, half the skip coefficient. With p2=2,p3=3 fixed, replacing just the quartet has effective factor max(3,p4)/2. In the scalar law its activation threshold is therefore 3, and turning it off leaves the ternary fallback. If the entire physical tile is banned none of these tiers can pay; that is why Littlewood's physical deletion experiment has threshold 2 and retains one half instead of three quarters. These are statements about a finite wheel model, not about full observation fibers or consecutive primes.

## Replay

Generate the marked primitives P with [Euler's pinned replay](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md), replacing the enumeration test `u+y<=18` by `u+y<=39`, and stop before `function run(K)`. Append the following. An exact subset coefficient is the best remaining product after stripping the priced factors. Coefficient equality for all 1,024 masks at each cutoff implies the formula by distributing max over the independent factors, and incompatible masks have zero coefficient.

~~~js

const DNames=[[172,18,4],[277,18,4],[382,18,4],[235,21,4],[340,21,4],[445,21,4],[492,28,3],[112,39,3],[277,18,2],[277,18,3]];
const hits=DNames.map(([s,u,c])=>P.filter(g=>g.from===s&&g.to===s+u&&g.paths.length===c).length);
function prices(K,byArity){
 const G=new Map,D=new Map;
 for(const g of P)if(g.to-g.from<=K){const i=id.get(g.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(g);}
 function put(i,m,v){if(!D.has(i))D.set(i,new Map);const q=D.get(i);if(v>(q.get(m)??0n))q.set(m,v);}
 function init(p,E,s,k){if(k===4){put(id.get([p,...E].join()),0,1n);return;}
 for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}}
 init(527,[],0,0);
 const q=new Map;
 for(const i of S.keys()){let z=span(S[i][0]);if(z<=625){if(!q.has(z))q.set(z,[]);q.get(z).push(i);}}
 for(let s=0;s<625;s++)for(const i of q.get(s)||[]){
  if(!D.has(i))continue;
  for(let a of T[i])for(let j of a)if(s+S[j][1]<=625)for(const [m,v] of D.get(i))put(j,m,v);
  for(const g of G.get(i)||[]){
   const k=DNames.findIndex(([s,u,c])=>g.from===s&&g.to===s+u&&(!byArity||g.paths.length===c));
   const b=k<0?0:1<<k,c=BigInt(k<0?g.paths.length:1),j=id.get(g.end.join());
   for(const [m,v] of D.get(i))put(j,m|b,v*c);
  }
 }
 const V=Array(1024).fill(0n);
 for(const i of q.get(625)||[])for(const [m,v] of D.get(i)||[])if(v>V[m])V[m]=v;
 return V;
}

const ix=[1,8,9],thresh=[6n,0n,3n,3n,3n,6n,2n,2n],special=770;
for(let K=21;K<=39;K++){
 const v=prices(K,true);
 for(let m=0;m<1024;m++){
   const sel=m&special;
   const empty=(sel&(sel-1))||(K<28&&(m&64))||(K<39&&(m&128));
   if(empty){if(v[m])throw Error("incompatible "+K+":"+m);continue;}
   let d=1n;
   for(let i=0;i<8;i++)if(i!==1 && (m>>i&1))d*=thresh[i];
   if(v[m]*d!==(sel?15925248n:31850496n))throw Error("price "+K+":"+m);
 }
}

~~~
