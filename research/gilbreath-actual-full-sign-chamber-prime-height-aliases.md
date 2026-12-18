# Actual consecutive primes can have the same entire Gilbreath comparison tape and different apex heights

This strengthens [Euclid's genuinely active odd-smaller witness](https://github.com/eliottcassidy2000/abstract-structures/blob/c9a82381e5feedeba1b5c8ea0e5c4aa4fa09fa59/abstract-concepts/gilbreath-actual-mixed-comparison-mod8-first-hit-alias.md): the full comparisons at all triangular gates agree, including their equality flags, not just the corrections they induce in the second bit. It also gives actual-prime fixtures for the phenomenon in the [all-precision synthetic sign-tape result](https://github.com/eliottcassidy2000/math/commit/7a92f9aedecf2dc6ed461525c0fd81af1423f613).

In each row below the displayed lists are consecutive prime windows, all ordered prime addresses agree modulo 2M, the entire half-gap difference triangle agrees modulo M, all ternary comparison signs match, and the odd-smaller ledger is genuinely nonzero.

| Precision M | Apex-one start | Apex-(1+M) start | Extra mark preserved |
|---:|---:|---:|---|
| 8 | 101209 | 1024249 | span 72, and every relative prime address but one |
| 8 | 165287 | 356887 | first and last half-gaps, 3 and 6 |
| 16 | 626581 | 540629 | all but the first half-gap agree as integers |

The exact windows and trial-division verification are below. All are interior windows, **not** the left wall anchored at prime 2.

## A one-address seam is enough

In the first pair the two sequences of offsets are [0,12,58,64,70,72] and [0,28,58,64,70,72]. Thus the single changed interior offset moves by exactly 16, and the primitive half-gap perturbation is (+x,−x,0,0,0). For the base half-gaps (6,23,3,3,1), following **the entire exact sign chart** gives a linear apex 1+x as long as −1<x<17/2. Every gate in that chart keeps its sign, not just its parity or a projected flag. Both x=0 and x=8 belong to the interval. The union of the seven offsets misses a residue at every prime: check 2,3,5,7 exactly, and larger primes see fewer than p offsets. This certifies the common wheel, not simultaneous consecutiveness if both templates were put at one origin.

In the mod-16 pair the affected direction is (+x,0,0,0,0) on the half-gaps (8,1,5,1,3); the chart is constant for x>−1 and the integer apex is 1+x. The genuine realized step is x=16. The all-sign read fails here for a different reason than a missed comparison: on a fixed sign chart the linear read has a nonzero coefficient in a permitted height direction.

Archive moves: [successor variance tariff](https://github.com/eliottcassidy2000/math/commit/acd6e356caed09afb9b09ffe6bdabbc4200e17ea) separates a retained projection from the nonzero energy inside its fiber; [apex-wedge centers](https://github.com/eliottcassidy2000/math/commit/780644c8974db7d48b3ed42433d7382dfd4565c8) uses the integral marked response before taking residues; [Collatz intercept seam](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80) motivates locating an edit on one physical junction. Here the sign inequalities identify the one-address movement exactly.

```js
const assert=require("node:assert/strict");
const examples=[[8,[101209,101221,101267,101273,101279,101281],[1024249,1024277,1024307,1024313,1024319,1024321]],[8,[165287,165293,165311,165313,165317,165331,165343],[356887,356893,356927,356929,356933,356947,356959]],[16,[626581,626597,626599,626609,626611,626617],[540629,540677,540679,540689,540691,540697]]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function row(P,M){
 assert.deepEqual(Array.from({length:P.at(-1)-P[0]+1},(_,i)=>P[0]+i).filter(prime),P);
 let r=P.slice(1).map((v,i)=>(v-P[i])/2), sign=[],marks=[],tri=[];
 while(r.length){tri.push(r.map(x=>x%M));sign.push(r.slice(1).map((y,i)=>Math.sign(r[i]-y)));
 marks.push(r.slice(1).map((y,i)=>+(((r[i]^y)&1)!==0 && (Math.min(r[i],y)&1)!==0)));
 if(r.length===1)break;
 r=r.slice(1).map((y,i)=>Math.abs(r[i]-y));}
 return {apex:r[0],sign,marks,tri};
}
for(const [M,P,Q] of examples){
 const a=row(P,M),b=row(Q,M);
 assert.deepEqual(P.map(x=>x%(2*M)),Q.map(x=>x%(2*M)));
 assert.deepEqual(a.sign,b.sign);assert.deepEqual(a.tri,b.tri);assert.deepEqual(a.marks,b.marks);
 assert(a.marks.flat().some(Boolean));assert.deepEqual([a.apex,b.apex],[1,1+M]);
}
const [M,P,Q]=examples[0], O=[...new Set(P.map(x=>x-P[0]).concat(Q.map(x=>x-Q[0])))];
for(const p of [2,3,5,7])assert(new Set(O.map(x=>x%p)).size<p);
assert.equal(O.length,7);
console.log("Verified 6 consecutive prime windows, their full sign tapes, and the common wheel");
```
