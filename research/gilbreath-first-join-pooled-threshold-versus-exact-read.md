# The first Gilbreath join: pooled thresholds versus an exact integer read

At the 353,917 anchor, use [the integer-lift model and exact named-read census](https://github.com/eliottcassidy2000/math/blob/f33c55cbb3a9c37280c83d563fc6eff1ce5c5cd3/research/hardy-gilbreath-two-register-regeneration-exact-named-read-budget.md). Pin the six early heights at their measured values. This note asks what pooled reads can certify the actual outgoing mark (6,7). It does not claim a better named-height budget or that arbitrary lifts occur among consecutive primes.

## The exact three-coordinate region

The carry at depth 7 is 6. At depth 11 its possible values are exactly `{1,3,5}`: the odd height at site 7 realizes all three values at depth 8, and the intervening even heights preserve that set as possible values. Name the heights at sites 11,12,13 as `2i+1,2j,2k`, where each index runs from 0 to 3. For a given triple to certify the last address 7 regardless of the unread intermediate heights, no carry from depths 12 onward may equal 6. The cap is always 6. The binary tail cannot revive an even carry of magnitude at most 4 to 6.

If i=3, incoming carry 1 creates 6 at depth 12. Otherwise the possible depth-12 carries are {0,2,4} when i=0 or 2 and {0,2} when i=1. Thus j=3 fails (choose depth-12 carry 0), and all j≤2 leave magnitude at most 4. If k≤2 this suffices; if k=3, it works precisely when 2j is absent from the depth-12 set, i.e. i=1 and j=2. So the exact region certifying the actual record is
```
i <= 2, j <= 2, and (k <= 2 or (i,j) = (1,2)).
```
It contains 28 of 64 triples. This is a universal certificate over the remaining unknown carry, not a statement that every lift on the complement changes the record.

## A sharp pooled read separation

The marked triple is (1,1,1). One linear yes/no threshold through any halfspace cannot certify it: it is the barycenter of the three bad triples (3,0,0), (0,3,0), (0,0,3). Any halfspace containing the barycenter contains at least one vertex, for strict or nonstrict thresholds and either answer. The lower bound is for a threshold on the three suffix heights; it does not cover a threshold that also depends on the hidden middle heights. Two threshold reads suffice: check `i+j <= 2` and `k <= 2`. They put the triple in the safe box, including the actual case.

One *exact* nonnegative-integer pooled read instead suffices: `2i+2j+3k=7` forces `k=1, i+j=2`. The other possibilities are excluded by parity or size. The minimum sum of integer weights is 7; the finite replay below checks every smaller total. If the stronger assignment is to decide the whole universal safe region from one positive integer sum, then the minimum total weight is 21, achieved only by the permutations of (1,4,16). In that optimal sum the three base-four digits are fully decoded. So the physically useful compression is selective to the marked receipt.

```js
const safe=(i,j,k)=>i<=2&&j<=2&&(k<=2||i===1&&j===2);
const T=Array.from({length:64},(_,u)=>[u>>4,(u>>2)&3,u&3]);
const thresholds=(t)=>t[0]+t[1]<=2&&t[2]<=2;
if(T.filter(d=>safe(...d)).length!==28||
   T.some(d=>thresholds(d)&&!safe(...d)))throw Error('safe box');
const S=(a,b,c,[i,j,k])=>a*i+b*j+c*k;
if(T.some(d=>S(2,2,3,d)===7&&!safe(...d)))throw Error('exact pool');
const global=[];
for(let w=0;w<=21;w++)for(let a=0;a<=w;a++)for(let b=0;b<=w-a;b++){
 const c=w-a-b;
 if(w<7&&T.every(d=>S(a,b,c,d)!==w||safe(...d)))throw Error('smaller exact pool');
 if(Math.min(a,b,c)===0)continue;
 const m=new Map();let ok=true;
 for(const d of T){const k=S(a,b,c,d),s=safe(...d);
 if(m.has(k)&&m.get(k)!==s)ok=false;m.set(k,s);}
 if(ok)global.push([w,...[a,b,c].sort((x,y)=>x-y)]);
}
if(global.length!==6||global.some(s=>s.join()!=='21,1,4,16'))throw Error('global pool');
```

The unsigned carry makes the safe region a union, not one convex halfspace. Compare the [finite overlap criterion for marked integral rows](https://github.com/eliottcassidy2000/math/blob/8ca675c1795a73971603ece4d04db85db6ea6202/research/gilbreath-guarded-products-two-ended-stop-and-terminal-height.md#marked-lattice-interpretation): it is the fiber through the marked representative that matters for a certificate. Reconstructing the entire reduction is a strictly stronger design problem.
