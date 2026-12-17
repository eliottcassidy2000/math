# One universal bit at gap nine: mod 15 with two exceptions

For the width-thirteen pinned four-gram report, inspect the ninth half-gap x and return the fixed bit
     
    B(x)=1 iff x is not 12 or 16 and x mod 15 is in {0,1,3,6,7,9,10,12}.

This decides first-failure depth using the supplied record, even if the two admissible tapes have different wheel starts. It is sharp: zero bits fails. It needs no record-dependent threshold and improves on [the optimal monotone quantizer](https://github.com/eliottcassidy2000/math/blob/dfda73c8425c5dc01df46a9c22945c59add9ac15/research/gilbreath-width-thirteen-universal-slot-nine-quantizer.md) by allowing nonmonotonicity. It does not coarsen the four ordered bins, whose [confusability graph is K₄](https://github.com/eliottcassidy2000/math/blob/b1d2a5fdd72c0fff4c1b1ca7709c4c6ea9fba8e4/research/gilbreath-slot-nine-quantizer-confusability-k4-and-binary-faults.md); its exceptions evade [Hardy's periodic obstruction](https://github.com/eliottcassidy2000/math/blob/70c37dbcafbe677a47eeea0730cc4de4464c2744/research/gilbreath-fourgram-gap-nine-no-periodic-read.md). No claim of consecutive-prime realization is made.

Use [the 36 first-hit templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). At least one ninth gap is a fixed literal from P={2,4,6,8,10,12,16}. When the other value is outside P, the mod-3 and mod-5 wheels leave these necessary pairs (pinned value; other value mod 15):
     
    (2;3), (4;7), (8;0,9,12), (10;4), (16;1).
     
These match different colors. When both values are in P, assign exact values before wheel tests. The odd wheels through 23 retain only pairs {6,12}, {8,12}, {6,8}, {4,10}. Only {8,12} has equal bits. It has the common-tail prefixes, up to exchange,
     
    1,2,4,8,10,8,12,10,8,10,8,10
    1,2,4,8,10,8,10,8,12,10,8,10.
     
Both prefixes are safe; a pinned tail 12 gives equal first-failure depths, and a free tail can distinguish them only if it lies in exactly one of the two finite inverse-fold safe sets. All such tails fail a small prime wheel. This step is what lets the two vertices 8 and 12 share a color; admitting them by independent coarse reads would falsely create a triangle.

### Exact replay

Append after the linked 36-template replay, removing its final return; it uses its `keep`, `ad`, and `ex`. No numerical cutoff on a free gap or tail is used.

```js
const P9=[2,4,6,8,10,12,16], W9=[3,5,7,11,13,17,19,23];
const bit9=x=>x!==12&&x!==16&&[0,1,3,6,7,9,10,12].includes(x%15);
function allowed9(a,b,V,ps){return ps.every(p=>ad(a,b,V.length,p,a.map(k=>V[k]===null?-1:V[k]%p),false));}
function depth9(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
for(const [a,b,V0] of keep.values()){
 const v=V0.slice(),i=a[8],j=b[8];
 if(v[i]===null&&v[j]===null)throw Error("two free ninth gaps");
 const u=v[i]===null?i:v[j]===null?j:-1, fixed=v[i]??v[j];
 if(!P9.includes(fixed))throw Error("unlisted pin");
 if(u>=0){
   for(let r=0;r<15;r++){
     v[u]=r;
     if(allowed9(a,b,v,[3,5])&&bit9(r+30)===bit9(fixed))throw Error("free ninth gap fails");
   }
   v[u]=null;
 }
 for(const x of u<0?[0]:P9.filter(x=>!V0.includes(x))){
   if(u>=0)v[u]=x;
   if(bit9(v[i])!==bit9(v[j])||!allowed9(a,b,v,W9))continue;
   if([v[i],v[j]].sort((a,b)=>a-b).join(",")!=="8,12")throw Error("pin collision");
   const f=v.indexOf(null);
   if(f<0){
     if(depth9(a.map(i=>v[i]))!==depth9(b.map(i=>v[i])))throw Error("fixed tail collision");
     continue;
   }
   if(f!==v.lastIndexOf(null)||a.indexOf(f)!==12||b.indexOf(f)!==12)throw Error("not common tail");
   const p=a.slice(0,12).map(k=>v[k]),q=b.slice(0,12).map(k=>v[k]);
   if(depth9(p)!==13||depth9(q)!==13)throw Error("unsafe prefix");
   const aa=new Set(ex(p)),bb=new Set(ex(q));
   for(const z of new Set([...aa,...bb])){
     if(aa.has(z)===bb.has(z)||v.includes(z))continue;
     v[f]=z;
     if(allowed9(a,b,v,W9))throw Error("free tail collision");
     v[f]=null;
   }
 }
}
```

### Two exceptions are necessary at period 15

For any bit agreeing with some period-15 bit off a finite exception set, at least two exceptional inputs are necessary. The actual conflict path 12—6—8—27 forces opposite bits at its endpoints. They are congruent mod 15, so at least one of 12,27 is exceptional. Separately, the conflict edge 16—61 joins another congruent pair, forcing an exception in that disjoint pair. These are constraints on the readings of whole actual half-gap values, not on the four ordered bins. The bit above attains both lower bounds at once, with exceptions 12 and 16.

Witness rows, in path order and then for the separate edge; the last two numbers in each row are its two first-failure depths:
     
    [[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12]
    [[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6]
    [[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2],8,6]
    [[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]

Each pair has the same pinned four-gram record and common admissibility at every prime. Check cumulative offsets modulo 2,3,5,7,11,13,17,19,23; the union has fewer than 29 sites and hence needs no larger check.

### Fifteen is the least possible eventual period

Even an arbitrary finite list of exceptions cannot reduce the least eventual period below 15, in the common-wheel model. For separate starts **every** eventual period must be divisible by 15.

Use the following three pairs of twelve-gap prefixes. In each row one ninth gap is the displayed pin, the other is X, denoted -1 in the arrays. Append the same positive arbitrary gap Y to the two prefixes:
     
    [8,[1,2,4,8,10,8,10,8,-1,10,8,10],[1,2,4,8,10,8,-1,10,8,10,8,10]]
    [10,[1,2,4,8,10,8,10,8,-1,8,10,8],[1,2,4,8,10,8,-1,8,10,8,10,8]]
    [4,[1,2,4,8,16,2,4,8,-1,8,16,2],[1,2,4,8,-1,8,16,2,4,8,16,2]]

The four-gram records agree for each pair: these are the matched patterns in the same template list (equivalently expand the gram records with X,Y kept as symbols). For X>40 the respective first-failure depths are (8,6), (8,6), (6,4), regardless of Y: the first differing left edge involving X is X−15, and the earlier fixed failure on the latter first prefix is 3. This also follows by taking the eventual sign of each affine difference in the first twelve rows; every sign stabilizes by 40. There is already an actual common-wheel edge between pins 4 and 10, as in the earlier pin audit (e.g. use X=23, Y=1 in the associated {4,10} template with a shared final gap: the [five witness dossier](https://github.com/eliottcassidy2000/math/blob/e5ef92a42ebe2132dae0b60a1264dff604c21fc3/research/gilbreath-fourgram-classify-all-ten-optimal-fixed-comparison-banks.md) lists this pair with depths 7,5).

For each prime through 23 let R_j(p) be the set of X residues that admit some Y modulo p in schema j. Compute this by scanning the p² pairs of residues and checking the cumulative-offset union for common start, or checking the two offset sets separately. All R_j(p) are nonempty. For schemas with pins 8 and 10, and with pins 8 and 4, the first residue-set intersection is empty **only at 3**, in both models. For pins 10 and 4 it is empty only at 5 and 7 in the common model, and only at 5 in the separate-start model.

If an eventual period L is not divisible by 3, for each of the first two pairs of schemas choose X_1 and X_2 congruent mod L, both arbitrarily large, with one legal Y each. At primes dividing L the necessary intersections are nonempty; at other small primes use independent legal residues. CRT handles both prime powers dividing L and the finitely many wheel primes, and primes above 23 see fewer than 29 sites. This forces pin 8 to share a bit with both pin 10 and pin 4, contradicting their edge. The pair of schemas at pins 10 and 4 similarly rules out L unless 5 or 7 divides L in the common model, and unless 5 divides L in the separate model. Thus the least common-wheel choice is 15; the one-bit construction achieves it with the two optimal exceptions for that period.

The finite intersection checks can be reproduced with this short code (Q is the array of the three rows above):
     
```js
function conflicts(Q,j,k,joint){
 const pp=[3,5,7,11,13,17,19,23];
 function read([_,a,b],p){
   const S=new Set();
   for(let x=0;x<p;x++)for(let y=0;y<p;y++){
     const v=[a,b].map(w=>{let q=0,M=1;for(const z of [...w,y]){q=(q+(z===-1?x:z))%p;M|=1<<q;}return M;});
     if((joint?[v[0]|v[1]]:v).every(M=>M!==(1<<p)-1))S.add(x);
   }
   if(!S.size)throw Error("empty family");
   return S;
 }
 return pp.filter(p=>{const a=read(Q[j],p),b=read(Q[k],p);return ![...a].some(x=>b.has(x));});
}
for(const joint of [true,false]){
 const got=[[0,1],[0,2],[1,2]].map(([i,j])=>conflicts(Q,i,j,joint));
 if(JSON.stringify(got)!==JSON.stringify([[3],[3],joint?[5,7]:[5]]))throw Error("period obstruction");
}
```
