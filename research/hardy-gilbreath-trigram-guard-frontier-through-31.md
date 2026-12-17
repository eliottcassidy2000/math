# Trigram guard frontiers: scalar Pareto pruning loses winners

Extend [the through-19 complement census](https://github.com/eliottcassidy2000/math/blob/2343823455acc2d8007e709561212ef9d2393b3d/research/gilbreath-trigram-wheel-complement-pareto.md) on [the sharp span and separation templates](https://github.com/eliottcassidy2000/math/blob/a8af802128154141c674a46661a0d9c3d89349de/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md). Keep *all* required sites clear in both windows. Count unwanted even sites forced composite on each side. The shared-origin pair is a simultaneous phase-scoring model, not a claim that two different consecutive windows can share their first prime.

| Chart | 19 | 23 | 29 | 31 |
|---|---|---|---|---|
| Shared span 176 | (60,60) × 2 | (62,62) × 8 | (64,64) × 8 | (66,66) × 16 |
| A18 then B18, offset 180 | (36,37) × 2; (37,36) × 7 | (37,38) × 7; (38,37) × 19 | (37,40) × 6; (40,39) × 6 | (39,42) × 3; (42,41) × 2 |
| B18 then A18, offset 450 | (36,36) × 1 | (37,37) × 1; (38,36) × 1 | (37,39) × 1; (38,38) × 9; (39,37) × 5 | (36,41) × 2; (38,40) × 3; (39,39) × 34; (40,38) × 16 |

In the offset-450 chart, **17 of the 34** optimal balanced through-31 phases descend from the strictly dominated through-19 score (36,35), not (36,36). So do 8 of 16 at (40,38). Concrete balanced class: **75,189,716,417 mod 200,560,490,130**, whose residue through 19 is **7,419,227**. The best possible smaller count is 39. The offset-180 optimum sum 83 agrees with [the independent through-31 result](https://github.com/eliottcassidy2000/math/blob/1d8c30a2325c26a810920311c2962044056b1a35/research/gilbreath-trigram-wheel-31-sharp-composite-coverage-and-separation.md).

Why scalar dominance breaks: the next prime extends each **named mask** by union. Componentwise inclusion of the masks *is* preserved under any common extension by CRT, so it works for optimizing scores, though not for counting ties or bounding the height of starts. Through 19 the numbers of distinct masks / maximal distinct masks are 584/470, 32/31, 12/6. This is the atlas's [address-preserving audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) applied to omitted sites.

## Proof and replay

At p take exactly the residues r for which no required x has r+x=0 mod p. Add to each mask exactly those unwanted x with r+x=0 mod p. The choices are independent by CRT, and for starts above the prime cap every mark certifies compositeness. This proves the enumeration is exhaustive for these wheel objectives. No required site is certified prime.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31], caps=[19,23,29,31];
const O=w=>{let z=0;return [0,...w.map(t=>z+=2*t)]};
const A=b=>O([1,2,4,6,b,2,4,b,2,1]), B=b=>O([1,2,4,b,2,4,6,b,2,1]);
const nbits=m=>{let n=0;for(;m;m&=m-1n)n++;return n;};
const E=w=>Array.from({length:(w.at(-1)-w[0])/2-1},(_,i)=>w[0]+2+2*i).filter(x=>!w.includes(x));
const Z=[[A(33),B(33)],[A(18),B(18).map(x=>x+180)],[B(18),A(18).map(x=>x+450)]];
const census=Z.map(([a,b])=>{
 const R=[...new Set([...a,...b])], e=[E(a),E(b)];
 const C=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>R.every(x=>(x+r)%p!==0))
  .map(r=>e.map(S=>S.reduce((m,x,j)=>(x+r)%p===0?m|(1n<<BigInt(j)):m,0n))));
 const K=caps.map(()=>new Map()),L=[];
 function go(i,x,y,pre){
  const c=caps.indexOf(P[i-1]);if(c>=0){
   const k=nbits(x)+','+nbits(y);if(c===0){pre=k;L.push([x,y]);}
   const h=K[c].get(k)??[0,0];h[0]++;h[1]+=pre==='36,35';K[c].set(k,h);
  }
  if(i<C.length)for(const [a,b] of C[i])go(i+1,x|a,y|b,pre);
 }
 go(0,0n,0n,'');
 const U=[...new Map(L.map(([x,y])=>[x+','+y,[x,y]])).values()];
 const top=U.filter(([x,y])=>!U.some(([u,v])=>(u!==x||v!==y)&&(u|x)===u&&(v|y)===v));
 const f=K.map(m=>{const V=[...m].map(([s,h])=>[...s.split(',').map(Number),...h]);
  return V.filter(([a,b])=>!V.some(([u,v])=>u>=a&&v>=b&&(u>a||v>b))).sort((a,b)=>a[0]-b[0]);});
 return {masks:[U.length,top.length],f};
});
if(JSON.stringify(census)!==JSON.stringify([{"masks":[584,470],"f":[[[60,60,2,0]],[[62,62,8,0]],[[64,64,8,0]],[[66,66,16,0]]]},{"masks":[32,31],"f":[[[36,37,2,0],[37,36,7,0]],[[37,38,7,0],[38,37,19,0]],[[37,40,6,0],[40,39,6,0]],[[39,42,3,0],[42,41,2,0]]]},{"masks":[12,6],"f":[[[36,36,1,0]],[[37,37,1,0],[38,36,1,0]],[[37,39,1,0],[38,38,9,4],[39,37,5,3]],[[36,41,2,0],[38,40,3,0],[39,39,34,17],[40,38,16,8]]]}]))throw Error(JSON.stringify(census));
const x=75189716417, [a,b]=Z[2];
if(x%9699690!==7419227||P.some(p=>[...a,...b].some(t=>(x+t)%p===0)))throw Error('guard');
const s=(w,k)=>E(w).filter(t=>P.slice(0,k).some(p=>(x+t)%p===0)).length;
if([s(a,8),s(b,8),s(a,11),s(b,11)].join()!=='36,35,39,39')throw Error('scores');
```
