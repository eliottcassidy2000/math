# Two aspect tests give paths, not arbitrary collision graphs

The [least-nondivisor stretch theorem](https://github.com/eliottcassidy2000/math/blob/f687e9bd3a2e7fa0cc2d51c64ce3516f16f21705/research/mondrian-universal-least-nondivisor-stretch.md) seeks one aspect that works for a given bank. Here the quantifiers are exchanged: prescribe two aspects and keep a largest sub-bank that works at **both**. A bank means distinct oriented heights h dividing the common tile area T. Tile deletion here is a compatibility calculation, not a new dissection.

For an integer stretch (a,b), with a vertical and b horizontal, two distinct heights collide exactly when their product is C=bT/a. Thus a named aspect is a partial matching: on the positive rationals the partner map is the involution h↦C/h, with self-pairs ignored and missing heights dropped. This is the exact partner version of the [square-sum atlas's distinction between matched and full-fiber contacts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md#hensel-matchings-separate-strict-expansion-from-actual-palette-density).

## Two aspects

For distinct constants C₁,C₂ the union of the two matchings consists only of paths, including isolated vertices. A cycle must alternate between the two labels, hence after 2k edges its initial height h would become (C₂/C₁)^k h, unequal to h for k≥1. There can be no cycle, and degree is at most two.

A component of m vertices therefore contributes ⌈m/2⌉ survivors and ⌊m/2⌋ deletions, independently of the other components. For m odd the maximum set is unique, the alternating set containing both endpoints. For m=2r there are r+1 maximum sets: writing the r positions in increasing order i₁,…,iᵣ, the numbers iⱼ−(2j−1) are a nondecreasing sequence of zeros and ones. Multiplying these factors gives the exact number of maximum banks. After dictionary construction this takes linear time in the bank size in arithmetic/dictionary operations, without first factoring T. Looking at just the counts in the two matchings is insufficient in general because it omits their common endpoints.

## Full divisor bank, original aspect and one prime stretch

Write T=p^a U, p∤U, and test C₁=T,C₂=pT. Each unordered distinct pair {u,U/u} of divisors of U yields one 2(a+1)-vertex path, starting u and alternating complementary parts as the p-exponents on the u side climb from 0 to a. If U is a square its middle divisor instead yields one path on a+1 vertices: its exponents run 0,a,1,a−1,… until they meet. Self-pairs at the end are ignored. With ε=1 when U is a square and 0 otherwise, the maximum bank has size ⌈τ(T)/2⌉ and number
```
(a+2)^((τ(U)−ε)/2) × ((a+2)/2 if ε=1 and a is odd, otherwise 1).
```
The size floor follows from the path decomposition; alternatively all heights at most √T work simultaneously, and the original aspect alone supplies the upper bound.

## Sharp failure at three aspects

Take T=8 and heights 1,2,4. For C=2,4,8 the three contacts are respectively (1,2), (1,4), (2,4). These are literal vertical stretches by 4,2,1. Any two aspects permit two shapes, but all three together allow only one. This is a three-way obstruction in a bank of integer equal-area rectangles. It is not a statement about arranging them into a common box, a hardness result, or a proof about perfect square tilings.

## Replay

```js
for (let T=1;T<=300;T++) for (const p of [2,3,5,7]){
 let a=0,U=T; while(U%p===0){U/=p;a++;}
 const h=Array.from({length:T},(_,i)=>i+1).filter(x=>T%x===0);
 const G=h.map(x=>h.map((y,i)=>x!==y&&(x*y===T||x*y===p*T)?i:-1).filter(i=>i>=0));
 const seen=new Set(), sizes=[];
 for(let i=0;i<h.length;i++){
  if(seen.has(i))continue;
  const q=[i];seen.add(i);
  for(const j of q)for(const k of G[j])if(!seen.has(k)){seen.add(k);q.push(k);}
  if(q.reduce((s,j)=>s+G[j].length,0)!==2*(q.length-1))throw Error('not path');
  sizes.push(q.length);
 }
 const eps=Number(Number.isInteger(Math.sqrt(U)));
 const tau=Array.from({length:U},(_,i)=>i+1).filter(x=>U%x===0).length;
 const expected=Array((tau-eps)/2).fill(2*(a+1));
 if(eps)expected.push(a+1);
 if(sizes.sort((a,b)=>a-b).join()!==expected.sort((a,b)=>a-b).join())throw Error('profile');
 if(sizes.reduce((s,m)=>s+Math.ceil(m/2),0)!==Math.ceil(h.length/2))throw Error('size');
}
```
