# Allowing overlaps compresses 224 prime forms to exactly 212

The [twenty-tape phase lift](https://github.com/eliottcassidy2000/math/blob/5d59c4876a7366e4212639461b17a0193fae83dc/research/gauss-gilbreath-full-phase-five-guard-224-tuple.md) used twenty disjoint intervals. Keep the same twenty **tapes** and the additive row-plus-column structure on their two arrays, but let root-wheel phases vary. The sharp count of distinct required prime forms in an admissible guarded common-parameter layout is now **212**, not 224. Four overlaps save three forms each. In contrast, the [actual six-tape theta](https://github.com/eliottcassidy2000/math/blob/28d2853e511ed74d3a59aee4b91c882fbfd3b7cb/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md) cannot share even one prime between its intervals at large roots: six independently supplied blocks require 66 distinct primes.

## The exact overlap obstruction

Order the short rows by (3263,3245,3623,5423) and their columns by (453436,615436,633436,435436), with zero-based indices. The long tapes are the four eleven-gap alternatives. Distinct intervals of span 78 with roots above the small wheel primes can overlap only at an even positive shift at most 78. In the overlap their complete occupied offset sets must agree. Further, their retained unions cannot cover every residue at any prime up to the number of points; for the necessary test below we use only 2,3,5,7,11,13,17,19,23.

Testing all ordered pairs and shifts gives 446 adjacency-compatible overlaps before the residue test, but only **38** after it. Every survivor has shift +60 and its later tape is in short row 2, the prefix 3623. None involves a long tape. No survivor is horizontal on any short row other than row 2. Therefore horizontal overlap in row 2 is impossible in an additive chart: the same column difference would have to work in every row. Thus every overlap is *into* one of four named cells, each of which can have only one predecessor since the displacement is fixed. Each saves exactly three forms (the common prime offsets are +60,+66,+78 in the earlier interval). This proves at most twelve savings. Scanning just the six theta words gives no eligible pair. Equivalently those six have no nonempty proper suffix/prefix equality in their half-gap words, and their common required root residue 1 mod 5 blocks endpoint touching at +78.

## A simultaneous additive realization of the four overlaps, conditional on Dickson

Put short row 2 exactly 60 above row 3 in root coordinates, so the four earlier tapes are (5423+suffix) and the four later ones are (3623+suffix). Each of the four pair overlaps is admissible. At each prime p≤212 choose independent row phases R=(0,a,b+60,b) and choose each column phase c_j so that no retained offset in column j hits zero after adding its row and column phase. The replay below finds such a choice at every p. For example at p=7 use R=(0,0,0,3), C=(2,5,5,2); at p=11 use R=(0,0,5,0), C=(2,7,2,7). The four long tapes can share an independent common safe root phase at each small prime: use 271 at the wheel primes, 6 at 13, and for p≥17 choose any phase avoiding their union, which has fewer than seventeen offsets. These choices preserve both arrays' additivity and the exact 60 shift, not merely a shift congruence.

Assign a distinct guard prime p>212 to each omitted position (reusing guards is not needed). After imposing the required guard divisibility, the corresponding linear equation in free row/column phase variables defines an affine hyperplane. A retained form on a different coefficient vector restricts to a nonzero, nonconstant affine form on it: distinct coefficient vectors are nonproportional, since they are sums of independent row and column coordinate vectors. The only coincident coefficient vectors are the paired short cells forced by R_2=R_3+60. Within such a pair the retained constant offsets differ from the skipped offset by a nonzero integer of magnitude at most 138, by the agreement on the overlap. Thus no retained form vanishes identically on the guard hyperplane. The at most 212 bad proper hyperplanes cannot cover it over F_p.

Use CRT for all these finite prime choices, and choose lifts of the free independent rows and columns so that distinct coefficient groups of intervals are more than 138 apart. One can do this by taking sufficiently separated multiples of the CRT modulus in the free coordinates, with distinct sums; set the paired row exactly 60 apart after lifting. A common translation by that modulus varies all starts simultaneously. The 212 retained forms avoid local obstructions at checked primes; beyond them a prime has more than 212 residue classes and the slope is invertible. This gives an admissible layout with exactly four overlaps, saving 12 distinct prime forms, and every omitted integer is forced composite at large positive parameter. Simultaneous primality remains conditional. This result optimizes the number of forms, not the largest guard or the first root.

## Short replay for both finite tests

```js
const P=["3263","3245","3623","5423"], S=["453436","615436","633436","435436"];
const off=(s,a=0)=>[a,...Array.from(s,g=>a+=2*Number(g))];
const T=P.map(a=>S.map(b=>off(a+b))), L=["3335","5135","3353","5153"].map(s=>off(s+"4264351"));
const E=T.flat().concat(L), good=[];
let before=0;
for(let i=0;i<20;i++)for(let j=0;j<20;j++)if(i!==j)for(let d=2;d<=78;d+=2){
 const A=E[i],B=E[j];let ok=true;
 for(let t=d;t<=78;t++)if(A.includes(t)!==B.includes(t-d)){ok=false;break}
 if(!ok)continue;before++;
 const U=A.concat(B.map(t=>t+d));
 if([2,3,5,7,11,13,17,19,23].every(p=>new Set(U.map(t=>t%p)).size<p))good.push([i,j,d]);
}
if(before!==446||good.length!==38||good.some(([i,j,d])=>d!==60||(j>>2)!==2||i>=16))throw Error("overlaps");
for(let j=0;j<4;j++)if(!good.some(([a,b])=>a===12+j&&b===8+j))throw Error("paired overlap");
for(let p=2;p<=212;p++){
 let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break}if(!prime)continue;
 let found=false;
 for(let a=0;a<p&&!found;a++)for(let b=0;b<p&&!found;b++){
  const R=[0,a,(b+60)%p,b];
  found=S.every((_,j)=>Array.from({length:p},(_,c)=>c).some(c=>R.every((w,i)=>T[i][j].every(t=>(t+c+w)%p))));
 }
 if(!found)throw Error("small-prime phase "+p);
}
```
