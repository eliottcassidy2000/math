# The sharp span of a two-switch cube depends on its prime quantifier

Start with [the one-cut midpoint test and the span-84 cube](https://github.com/eliottcassidy2000/abstract-structures/blob/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0/abstract-concepts/gilbreath-one-cut-midpoint-erasure-cube.md) and [the residue-graph test](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9).

**Exact finite result.** With raw gaps at most ten, two independent interior label switches invisible after one absolute-difference cut need ordinary span **54** if each of the four settings need only be admissible on its own. With a **single** allowed starting phase for all four settings at every prime, the minimum is **84**. There is one 54-span cube and there are thirteen 84-span common-phase cubes, each counted up to reflection. There are no intermediate spans below 84 even for the separate-phase version. Here a switch must have a fixed neighbour on both sides and an outside gap on each side, with no endpoint exceptions.

The short witness is the [independently reported tape](https://github.com/eliottcassidy2000/math/commit/687fb11b9ee9e7d04cf153e3f7f6cff29b7959e8):
```
0,4,{6|10},12,16,22,30,{36|40},46,54.
```
At prime 7 its first switch forces the allowed starting class from 4 to 1 when 6 moves to 10. The second switch does not change that class. Consequently no common prime phase is possible, although each setting separately passes all congruences and the 7-wheel reads one hidden bit perfectly.

## Why the tiny enumeration is complete

Let the local normalized gap list around each moved label be (m,a,b,m). Erasure in one cut forces a,b to swap and the exterior gaps to equal the midpoint. There are four integral midpoint types. In raw half-gap units orient with the lower first inner gap: (2,1,3,2), (3,1,5,3), (3,2,4,3), (4,3,5,4). The middle two fail the *union* screen modulo 3, but their individual settings can each pass and must be included in the separate-phase census. Checking all four types leaves the numbers unchanged. This convention names each cube once before reflection: each lower first gap is chosen independently.

If moved labels are one site apart, flipping one changes the other's inner gap difference while leaving its required signed shift fixed, contradicting the swap equation. If they are two sites apart, flipping one changes the other's outside gap without its midpoint moving. At distance three they can share one outside gap and must use the same midpoint; otherwise their two boxes are disjoint, separated by a possibly empty bridge of raw half-gaps in {1,2,3,4,5}. These are all possibilities. Trim unneeded prefixes and suffixes before minimizing; removing labels never destroys admissibility or the switch boxes. Thus enumerate the two boxes, optionally share one boundary, or enumerate a short bridge.

Both admissibility predicates are hereditary under prefix growth. For any ordinary span at most 84 there are at most 43 labels plus two extra alternatives; no prime greater than 43 can be covered. Modulo each relevant prime, test the union for common phase, or test each of the four separate choices. Pointwise geometric independence of the two switches gives neither rule for free.

At span 84 all 26 oriented cubes have one box of each type (13 in each order), so reflection is free. At span 54 the oriented pair also uses one of each type and is exchanged by reflection. This is a statement about arithmetic phase compatibility, not real consecutive-prime occurrences or a Gilbreath proof.

## Replay

```js
const B=[[2,1,3,2],[3,1,5,3],[3,2,4,3],[4,3,5,4]], P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43];
function signature(w,centers,joint){
 let A=[0];for(let d of w)A.push(A.at(-1)+d);
 let C=centers.map(i=>[A[i],A[i-1]+w[i]]);
 const U=[...new Set([...A,...C.map(x=>x[1])])].sort((a,b)=>a-b);
 return {span:2*A.at(-1),A:A.map(x=>2*x),C:C.map(y=>y.map(x=>2*x)),U:U.map(x=>2*x),
   pass:(joint?[U]:[0,1,2,3].map(mask=>A.map((x,j)=>{
     const z=centers.indexOf(j);
     return z>=0&&(mask&(1<<z))?C[z][1]:x;
   }))).every(V=>P.every(p=>p>V.length||new Set(V.map(x=>2*x%p)).size<p))};
}
function census(cap,k,joint){
 let out=[];
 function step(w,C){
   let size=w.reduce((s,v)=>s+v,0);
   if(size>cap||!signature(w,C,joint).pass)return;
   if(C.length===k){const X=signature(w,C,joint);if(X.pass)out.push(X);return;}
   for(const box of B){
     if(w.at(-1)===box[0])step([...w,...box.slice(1)],[...C,w.length+1]);
     function pad(V,s){
       if(s+box.reduce((a,b)=>a+b,0)>cap||!signature(V,C,joint).pass)return;
       step([...V,...box],[...C,V.length+2]);
       for(let d=1;d<=5;d++)pad([...V,d],s+d);
     }
     pad(w,size);
   }
 }
 for(const box of B)step(box,[2]);
 return out.sort((a,b)=>a.span-b.span);
}
const u=census(42,2,true), v=census(42,2,false);
if(u.length!==26||u.some(x=>x.span!==84) || v.length!==28
   ||v.filter(x=>x.span===54).length!==2||v.filter(x=>x.span===84).length!==26)
 throw Error("census");
console.log(u.length,v.length,u[0],v[0]);
```