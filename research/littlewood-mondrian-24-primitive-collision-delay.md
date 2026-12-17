# Coprime Mondrian scales: the exact collision delay

This extends the [inverse least-area collision frontier](https://github.com/eliottcassidy2000/math/blob/c6e77fa69de35d27cd26e6a6f0870090279a8bb6/research/ramanujan-mondrian-exact-gap-least-area-collision-frontier.md) and uses the [primitive-scale sieve](https://github.com/eliottcassidy2000/math/blob/dc8540db87819c8e773a02b5240da34a1d66fbd5/research/mondrian-24-primitive-scale-gap-density.md). On the primitive 16,128×6,600 template the tile area is A=4,435,200 and the signed physical side gap is 24d, d=672u−275v. Call an axis scale (u,v) primitive if gcd(u,v)=1. This adds a requirement on the scale multipliers, not on the outside dimensions.

**One ray, one primitive point.** For any fixed equal-area layout, a collision ray has u/v=A/(w_i w_j) using the primitive template widths (take i=j to detect square tiles). If r/s is that ratio in lowest terms, the only primitive point on the ray is (r,s). Hence the same ratio can cause unmarked collisions at multiples of 672r−275s but only *one* signed gap can lose a primitive point because of it. With a finite number of forbidden slopes this makes the exceptional primitive gaps explicitly finite, under arbitrary extra valuation restrictions too.

For the pinned 24-tile pattern there are 262 distinct rays and hence 262 primitive collision points. They occupy **261 signed gaps: 136 positive, 125 negative**, with zero absent. Gap **d=61,600** is the only double fiber. Its forbidden primitive points are (275,448) and (825,1792). The nonprimitive points on the same progression can be skipped; the next primitive point is (1375,3136) and is geometrically valid.

The minimum-area unmarked primitive solution is affected at exactly **258** signed gaps (135 positive, 123 negative). The three collision gaps at which an earlier primitive solution already works are −142303, −13279 and 1018913. The worst delay in **primitive candidates** is two, uniquely d=61,600. The largest extra delay measured instead in raw Bézout steps from the first primitive candidate is **eight**, attained at d=104400 and 308000. These are different denominators for the delay. Under arbitrary extra constraints selecting a subset of the primitive candidates, geometry still rules out at most two of those candidates at any fixed gap; no bound of eight raw steps is asserted after adding such constraints.

## Relation to the arithmetic spacing

On a line (u,v)=(u₀+275t,v₀+672t), a prime can divide both only if it divides d. Since gcd(275,672)=1, each such prime excludes precisely one t residue. CRT translates the surviving t to the units modulo rad(|d|). If prescribed valuations restrict t to a progression t=t₀+Ks, discard the whole progression if a prime dividing K already forces a common factor. Otherwise, in the s-parameter only the primes dividing d but not K exclude an individual class. Their product R gives a translated unit set modulo R. If J(R) is the maximum spacing between successive units, the first strict primitive scale on any individually feasible marked progression is no later than 3J(R)−1 s-steps from its first nonnegative candidate index: the first unit is within J(R)−1 and at most two subsequent unit gaps can be lost to geometry. Away from the explicit 261 signed gaps only the initial unit wait is needed. Density alone does not give this delay.

## Exhaustive replay

The [pinned coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) use 13,200 height; divide vertical lengths by 2 to get this primitive template. Sorting positive Bézout points by t sorts their area since both coordinates increase strictly. No upper cutoff on d or t is needed: the distinct width products give every primitive geometric obstruction first.

```js
const w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960];
const A=4435200,gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),by=new Map;
for(const z of new Set(w.flatMap(x=>w.map(y=>x*y)))){
 const g=gcd(A,z),u=A/g,v=z/g,d=672*u-275*v;
 if(!by.has(d))by.set(d,new Set);
 by.get(d).add(u+","+v);
}
const done=[],skipped=[];
for(const [d,F] of by){
 let u=1;while((672*u-d)%275)u++;
 let v=(672*u-d)/275,t=0,lose=[];
 while(v<1){u+=275;v+=672;}
 for(;;t++,u+=275,v+=672){
  if(gcd(u,v)>1)continue;
  if(F.has(u+","+v)){lose.push(t);continue;}
  break;
 }
 (lose.length?done:skipped).push({d,t,lose});
}
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
eq([by.size,[...by].filter(([d])=>d>0).length,by.has(0)],[261,136,false]);
eq([...by].filter(([d,F])=>F.size>1).map(([d,F])=>[d,F.size]),[[61600,2]]);
eq([done.filter(x=>x.d>0).length,done.filter(x=>x.d<0).length],[135,123]);
eq(skipped.map(x=>x.d).sort((a,b)=>a-b),[-142303,-13279,1018913]);
const M=Math.max(...done.map(x=>x.t-x.lose[0]));
eq(M,8);eq(done.filter(x=>x.t-x.lose[0]===M).map(x=>x.d).sort((a,b)=>a-b),[104400,308000]);
eq(done.filter(x=>x.lose.length>1).map(x=>[x.d,x.lose,x.t]),[[61600,[0,2],4]]);
```
