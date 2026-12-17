# Exact four-mark taper conditioning and optimal spacings

[Euler’s stable square design](https://github.com/eliottcassidy2000/abstract-structures/blob/e62b7bdb466a4ca5b66ffcc406f007fa38a53b77/abstract-concepts/hardy-littlewood-four-mark-square-stable-taper.md) shows that four taper marks can tolerate two erasures without a near-resonant square. The full classification is small. Of the 64 directed complete banks on four ordered marks, **eight** have worst surviving absolute log gain 2 min(a,b,c); **four** have 2 min(a,b,c,|a−c|); the other 52 always have a two-erasure blind case. Here a,b,c are the successive positive spacings. At fixed total span B=a+b+c, the best worst-case log gain is exactly **2B/3**, attained precisely by equal spacing and one of the eight stable orientations. The second class has optimum B/2, uniquely in its spacing proportions a:b:c=1:1:2 or 2:1:1.

This optimizes the worst surviving *gain obstruction*, not the exact numerical norm of the recovery operator (tree transport coefficients also enter that norm). It protects a local equivalent test, not the actual twin-prime cancellation.

## Seven possible single-cycle erasure survivors

A two-erasure survivor is K₄ minus two edges, hence either a triangle with a pendant edge or a square. Every one of the four triangles and three squares can be the unique surviving cycle. All survivors remain connected, so the worst surviving absolute cycle log gain is the same for every named vertex. For fewer erasures the adversary cannot do worse. It is therefore exactly the minimum of the seven absolute signed cycle lengths, with weight +distance on right edges increasing in mark order and −distance on left edges, reversing sign if traversed backward.

Encode right edges by a bit mask with ordered edge list 01,02,03,12,13,23 (least-significant bit first). The eight stable masks are
```
13, 14, 19, 28, 35, 44, 49, 50.
```
For each, the seven forms include ±2a, ±2b, ±2c and every other form is a nonzero sum of those gaps with all coefficients of the same sign. The four resonance masks are
```
22, 26, 37, 41.
```
They additionally have the form ±2(a−c), and the remaining forms again have same-sign nonzero coefficients. Every other orientation has a zero form already as a formal polynomial: a monochromatic triangle or an identically balanced square. In the resonance class, choosing a=c kills the budget despite a positive minimum spacing.

## Exact replay of the symbolic classification

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const cycles=[[0,1,2],[0,1,3],[0,2,3],[1,2,3],[0,1,2,3],[0,1,3,2],[0,2,1,3]];
const stable=[], resonance=[];
for(let m=0;m<64;m++){
 const F=cycles.map(v=>[0,1,2].map(g=>v.reduce((s,i,k)=>{
  const j=v[(k+1)%v.length],lo=Math.min(i,j),hi=Math.max(i,j);
  if(!(lo<=g&&g<hi))return s;
  const e=E.findIndex(([a,b])=>a===lo&&b===hi);
  return s+(i<j?1:-1)*(m>>e&1?1:-1);
 },0)));
 if(F.some(v=>v.every(x=>x===0)))continue;
 for(let i=0;i<3;i++)
  if(!F.some(v=>Math.abs(v[i])===2&&v.every((x,j)=>j===i||x===0)))throw Error('missing gap');
 const mixed=F.filter(v=>v.some(x=>x>0)&&v.some(x=>x<0));
 if(mixed.length){
  if(mixed.some(v=>v[1]!==0||Math.abs(v[0])!==2||v[0]!==-v[2]))throw Error('other resonance');
  resonance.push(m);
 }else stable.push(m);
}
if(String(stable)!=='13,14,19,28,35,44,49,50'||String(resonance)!=='22,26,37,41')throw Error('classes');
```
For a stable orientation min(a,b,c)≤B/3 with equality only at equal gaps. For a resonance orientation, if min(a,b,c,|a−c|)=u, then b≥u, min(a,c)≥u and max(a,c)≥2u, so B≥4u. Equality is attainable at the stated asymmetric spacings. This gives the optimum and all its cases.

This complements [triangle-stable larger tournaments](https://github.com/eliottcassidy2000/math/blob/abf626abeb4c00a7a4ca1d019f719f24b8bf11a0/research/hardy-littlewood-tournament-triangle-robust-quantitative-stability.md), where one does not need square gains at all. The [K44 rectangle seam](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) separates an exact closure issue from a secondary phase; the [five-report mod-five four-bit test](https://github.com/eliottcassidy2000/math/blob/67aaec3582be59c936d85a46ae16cd153feab92d/research/gilbreath-mod-five-four-mask-bits-exact-five-error-correcting-reads.md) is another case where a small complete incidence structure yields a sharp limit. The proven endpoint optimization only concerns the weighted test's local inverse.
