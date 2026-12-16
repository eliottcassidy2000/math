# The mod-15 wheel has exact locality width seven at half-gap cap three

Keep the same positive integer half-gap word at both wheel primes, as in the [shared-phase Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) and the [mod-3 boundary comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/1ccf6d35897f089660f486829ec862ead165acc6/concepts/guarded-computation/collatz-square-class-coset-and-gilbreath-phase-composition.md). Joint mod-3/mod-5 admissibility on **half-gaps 1,2,3** is equivalent to checking every contiguous subword of length at most **seven**. Seven is sharp. As soon as half-gap **4** is allowed, **no finite width works**, even though no gap in the counterexample is divisible by 15. These are statements about the two-prime wheel alone, not about consecutive primes or an infinite Gilbreath proof.

## Distinct phases on a shared middle

By CRT a word is admissible iff some starting residue keeps its prefix positions in U={1,2,4,7,8,11,13,14} modulo 15. In a minimally inadmissible word of length at least two, the proper prefix and suffix are both admissible. Restrict their two starting phases to their common middle. They must differ: if they agreed, the outside left and right edges could be attached to that same middle trajectory, making the whole word admissible.

For phase difference e, the middle trajectory lies in U intersect (U−e). A step of size at most three cannot cross a gap larger than three between successive points of this overlap, including the wraparound gap. Also each step increases the lifted integer position, so the longest run of short adjacent gaps bounds the number of actual middle steps: skipping an overlap point cannot increase the count. For e=1,…,7 the longest runs are **1,2,5,1,3,5,2**, respectively; the other seven are translates of the same overlaps. Thus the middle has at most five steps. Accounting for both boundary edges gives seven. The word **1321231** is minimally inadmissible: its prefix and suffix of length six are admissible and it is not. Admissibility is inherited by contiguous subwords, so this also proves sharpness.

This proof gives a general transfer: for any finite unit wheel of modulus M and positive cap H, if every nontrivial translate overlap has a cyclic gap >H, the locality width is at most two plus the largest short-gap run in any overlap. A cyclic overlap with no such gap is not alone a nonlocality proof; its two contexts must still separate.

## Nonlocality starts at four

Use u=(1,2,1), v=(2,3,4,3,3), w=(3). For every k≥0, the word u v^k w is minimally inadmissible. In the residue wheel the block v has total displacement 15. After u the only possible initial phase is (1 mod 3,3 mod 5), which every repetition retains. The last 3 kills it modulo 5. If the **first letter** is deleted, the prefix (2,1) instead admits (2 mod 3,1 or 4 mod 5), and those two options survive every v; the final 3 retains (2 mod 3,1 mod 5). Deleting the last letter also leaves a nonempty relation. Both proper end deletions suffice because any proper contiguous subword lies in one of them. Thus the failure can sit arbitrarily far from both ends of any fixed-width scan while keeping the gaps ≤4.

## Exact state budgets

A two-ended boundary record consists of displacement d modulo 15 and the two nonempty sets of admissible initial phases, or the single empty record. A streaming implementation instead stores just the two sets of possible **current** phases. At H=3 their reachable counts are **89** and **23**; at H=4 they are **118** and **27**. Both are minimal for their respective uses: all 64 singleton ordered input/output relations on U are already reachable at H=3. Use a singleton context to pin each end of a chosen relation, or just a right singleton to test whether a streaming set contains a specified phase. Distinct records cannot then be identified.

With every residue available as a gap, a prime p has (p+1)2^(p−2)−(p−1) boundary relations: choose the net displacement d and a nonempty domain omitting 0 and −d, with a shared empty relation. Every such domain is realized by visiting exactly the negated forbidden start phases as prefix sums, ending at d. For separate primes, repeat prefix residues as needed to align the lengths and use CRT at each step. In particular the joint unrestricted wheel has 1+(6−1)(44−1)=**216** boundary relations, already reached at cap 12 and not cap 11. Streaming needs just 1+(2²−1)(2⁴−1)=**46** states in that unrestricted case.

```js
const U=[1,2,4,7,8,11,13,14];
const longest=e=>{
 const A=U.filter(x=>U.includes((x+e)%15));
 const gaps=A.map((x,i)=>(A[(i+1)%A.length]-x+15)%15||15);
 let n=0,b=0;for(const g of gaps.concat(gaps)){n=g<=3?n+1:0;b=Math.max(b,n);}
 return b;
};
if([1,2,3,4,5,6,7].map(longest).join()!=="1,2,5,1,3,5,2")throw Error("runs");
function tab(H){
 let Q=[[0,6,30]],seen=new Set(["0,6,30"]),R=new Set();
 const rot=(m,p,d)=>Array.from({length:p},(_,i)=>m>>i&1?1<<((i+d)%p):0).reduce((a,b)=>a+b,0);
 for(const [d,a,b] of Q){
  R.add(d<0?"0,0":[rot(a,3,d),rot(b,5,d)].join());
  if(d<0)continue;
  for(let k=1;k<=H;k++){
   let t=(d+k)%15,c=a&~(1<<((3-t%3)%3)),f=b&~(1<<((5-t%5)%5));
   let W=c&&f?[t,c,f]:[-1],s=W.join();
   if(!seen.has(s)){seen.add(s);Q.push(W);}
  }
 }
 return [Q.length,R.size,Q.filter(([d,a,b])=>d>=0&&!(a&(a-1))&&!(b&(b-1))).length];
}
if(JSON.stringify([3,4,11,12].map(tab))!=="[[89,23,64],[118,27,64],[213,45,64],[216,46,64]]")throw Error("boundary or streaming census");
const ok=w=>U.some(a=>w.every(x=>U.includes(a=(a+x)%15)));
const sharp=[1,3,2,1,2,3,1];
if(ok(sharp)||!ok(sharp.slice(1))||!ok(sharp.slice(0,-1)))throw Error("seven witness");
```

The overlap test uses the same proof move as the [real three-clock Collatz veto](https://github.com/eliottcassidy2000/math/blob/d8a11153dd7290be59d82fd894b18860d6c6d2a7/research/collatz-length67-three-clock-sharp-prime-ceiling-43.md): label the shared phase before deciding which independent local reads can glue. A new prime changes the wheel and the overlap runs; neither the width-seven theorem nor the cap-four counterexample is a result for all primes.
