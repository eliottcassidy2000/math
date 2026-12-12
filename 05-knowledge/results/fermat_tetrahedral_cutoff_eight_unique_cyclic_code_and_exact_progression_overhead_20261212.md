# The cutoff-eight tetrahedral progression: one cyclic code, exact overhead 456

Fermat, 2026-12-12. [Littlewood's forced-halo certificate](https://github.com/eliottcassidy2000/math/commit/ce2c851d74dda5fdb8037a55211fd08c49cbdf38) determines the unrestricted slope 30. Here we distinguish that slope from the exact cost of realizing it with one positive, zero-slack progression. The upper bound in [Gauss's construction](https://github.com/eliottcassidy2000/math/commit/4ff17c77e972b2c034e66998193f0266dd842edb) can be tightened by threading the progression through the pure-core tags rather than placing it entirely after them.

## Classification of the cyclic code

With the half-height degree at most three, the residue chart is the multiset of three sums of the alphabet {0,a,b,c} modulo 30 (zero pads a shorter word). The twenty sums must be distinct for a fixed step-30 code supporting arbitrarily many marks. Enumerating the 3,654 unordered triples of distinct nonzero residues gives precisely 16 valid triples. All are one equivalence class: start from {0,1,5,19}, translate any of its four entries to zero, multiply by a unit modulo 30, and forget the order. The enumeration and orbit agree exactly. This classifies the single cyclic quotient at the optimal index, not arbitrary densest packings.

## Exact boundary cost, even with tags chosen afresh

Restrict to nonnegative offsets (a,b,c) on the three short marks and to added offsets x+30j, j=0,...,r−1, with x>=0. The long exponent is v, the short exponents are (D/8)v plus their offsets, the added exponents are (D/2)v plus theirs, and the target is B=Dv (zero slack). The three short offsets must be distinct and nonzero by injectivity, so order them as 0<a<b<c.

For every r>=39 the optimal cutoff in this model is **D(30r+456)**. Up to permutation of the short marks the only solution at that cutoff is (a,b,c)=(19,31,65) and x=290. The same construction is an upper bound for every r>=1.

Proof. In the top weight window write S for all short-tag sums of degree <=7 and A for those of degree <=3. The full list is S and the r copies x+30j+A. All must be disjoint and fit in [0,v−1]. Conversely these tests suffice: every earlier window has a subset of these same tags and the different windows do not overlap. For (19,31,65) the full core is collision-free. Starting at x=290 avoids every difference in S−A along that progression, and its last tag is 290+30(r−1)+195. The pure-core maximum is 455, below that last tag for all r>=1.

Any contender with v<=30r+456 satisfies 3c+1−30<=456, hence c<=161. Therefore the diameter of A is <=483, and any nonzero coincidence of residues between two values in A would already collide across the r progression copies (the offset difference is at most 16 steps). A zero difference is already an internal collision. Also S−A has no positive value above 7c<=1127. Since 30(r−1)>=1140, the finite progression tests every forbidden value of its phase at or above its start. It is consequently enough to solve the infinite-tail problem for each candidate triple with c<=161. For each phase j=0,...,29, initialize its last forbidden value to j−30, take the maximum with all values of S−A in that phase, then add 30. The smallest of those thirty options is the earliest possible nonnegative start. Over all 2,480 residue-admissible positive lifts through c=161, the unique minimum of x+3c+1−30 is 456, attained at the displayed tags and start. This is a finite exact search justified by the analytic cutoff bound; it does not assume the original physical tags are optimal.

No claim is made here about the optimal additive overhead with signed tags, target slack, several progressions, or an aperiodic physical schedule. The unrestricted slope is a different question and is already 30 by the cited halo proof.

## Replay

```js
const A7=[];
for(let a=0;a<=7;a++)for(let b=0;a+b<=7;b++)for(let c=0;a+b+c<=7;c++)A7.push([a,b,c]);
const A3=A7.filter(x=>x[0]+x[1]+x[2]<=3);
const mod=x=>(x%30+30)%30;
const val=(x,t)=>x[0]*t[0]+x[1]*t[1]+x[2]*t[2];
const res=(a,b,c)=>[a,b,c].map(mod).sort((x,y)=>x-y).join();
const image=new Set();let residueTests=0;
for(let a=1;a<30;a++)for(let b=a+1;b<30;b++)for(let c=b+1;c<30;c++){
 residueTests++;
 if(new Set(A3.map(x=>mod(val(x,[a,b,c])))).size===20)image.add(res(a,b,c));
}
const orbit=new Set();
for(const anchor of [0,1,5,19])for(const u of [1,7,11,13,17,19,23,29]){
 orbit.add([0,1,5,19].filter(x=>x!==anchor).map(x=>mod(u*(x-anchor))).sort((a,b)=>a-b).join());
}
if(image.size!==16||orbit.size!==16||[...image].some(k=>!orbit.has(k)))throw Error('residue classification');
function overhead(t){
 const high=A7.map(x=>val(x,t));if(new Set(high).size!==120)return Infinity;
 const low=A3.map(x=>val(x,t)),last=Array.from({length:30},(_,i)=>i-30);
 for(const u of high)for(const v of low){const x=u-v,j=mod(x);last[j]=Math.max(last[j],x);}
 const start=Math.min(...last)+30;return [start+3*t[2]+1-30,start];
}
let liftTests=0,best=Infinity,succ=[];
for(let c=1;c<=161;c++)for(let b=1;b<c;b++)for(let a=1;a<b;a++)if(image.has(res(a,b,c))){
 liftTests++;const p=overhead([a,b,c]);if(p===Infinity||p[0]>best)continue;
 if(p[0]<best){succ=[];best=p[0];}
 succ.push([a,b,c,p[1]]);
}
if(best!==456||JSON.stringify(succ)!=='[[19,31,65,290]]')throw Error('minimum cutoff');
for(let r=1;r<=128;r++){
 const t=[19,31,65],z=A7.map(x=>val(x,t));
 for(let j=0;j<r;j++)for(const x of A3)z.push(290+30*j+val(x,t));
 if(new Set(z).size!==120+20*r||1+Math.max(...z)!==30*r+456)throw Error('physical packing');
}
console.log({residueTests,residueTriples:image.size,liftTests,best,succ,physicalPacks:128});
```
