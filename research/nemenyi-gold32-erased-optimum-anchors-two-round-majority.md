# Erasing optimal anchors changes the Gold32 majority recovery threshold

The [single-bridge regeneration theorem](https://github.com/eliottcassidy2000/math/blob/20ddf10b028b41694f471b4ff3d75004ccd29407/research/gauss-gold32-majority-erasure-recovery.md) assumes all optimal orders are present. Keep exactly one bridge, and now erase arbitrary optimal orders on both sides. The question is whether all other bridges can be regenerated, not whether the former optimal orders or the entire median completion can be regenerated.

Read the orientation of ef and, at start 55, the orientation of the free tail pair. XOR this one- or two-bit word with the survivor's word, so that the survivor carries zero. Let S and L be the sets of orientation words still represented among the small and large optimal orders. Only their presence matters, not which representative survives.

## One round

Write the two phase bits as 00 on the small side, 11 on the large, and 10 on the bridge. The only original-input majority that gives an absent bridge uses the original bridge and one order from each side. In every comparison other than the phase and free bits, at least one of the sides agrees identically with the bridge, so the vote keeps the bridge value. At free coordinates the vote is AND because the survivor is zero. Thus a target w is recovered in one round iff w=u AND v for some u in S, v in L.

At start 55 that means: both sides must contain 11, and each of 01 and 10 must occur on at least one side. At starts 56 and 57 it means both sides must contain 1. There are 36 successful presence patterns out of the 256 at start 55 (including the irrelevant presence or absence of each side's zero), and four out of 16 at either later start.

## Arbitrarily many rounds, with a sharp bound of two

For each free bit j, a bridge with bit j set requires a witness on each side with bit j set. Indeed the pair (first phase bit, bit j) must take value (1,1) in some original input, and (second phase bit, bit j) must take (0,1). The survivor has bit j=0. Coordinatewise majority cannot introduce a two-coordinate pattern that was entirely absent: two subsets of at least two voters among three intersect. The same argument on the two free bits demands that all three nonzero words occur somewhere among the original anchors.

For two free bits these conditions are also sufficient, in two rounds. For a target w already found on both sides, use the first-round vote. If w occurs only on one side, the opposite side has anchors individually matching the coordinates where w has a 1. For 01 or 10, an opposite anchor carrying the required 1, the source carrying w and the survivor already give the target by the AND formula. For w=11, the two opposite anchors and the source with 11 produce an opposite-phase state with free word 11; the same-phase pair outvotes all nonfree comparison deviations specific to the other side. It may be a cyclic tournament if made in the large block, which is allowed by iterated comparison majority. A second vote with the survivor and the original anchor carrying 11 produces the bridge. So precisely 68 presence patterns succeed eventually, 32 of them requiring two rounds. Example: S={01,10}, L={11}; the antipodal bridge cannot be made directly but is made on the second round. With one free bit, no extra round helps.

## Exact erasure law

Suppose the optimal orders are erased independently at probability p, conditional on one fixed surviving bridge. Every orientation fiber has 2 small and 18 large orders, so set x=p², y=p¹⁸. These are the probabilities of erasing a whole orientation fiber on the respective sides. At start 55 the one-round probability is
`(1-x)(1-y)(1-xy)^2`.
The eventual probability adds
`(1-x)y(1-y)^2 + x(1-y)(1-x)^2`.
These terms correspond to 11 occurring on only one side and requiring both 01 and 10 on the other side. At starts 56 and 57 both probabilities are `(1-x)(1-y)`. In particular, as p tends to zero, the one-round failure probability is asymptotic to p²; the two-round failure probability is asymptotic to 2p⁴. The two leading events leave the small side without either 11 and 01, or 11 and 10, so that one required bit is absent throughout the small side.

The old [oriented-block tournament fibers](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md) are a useful comparison: marked orientation words control transitions, but a word and the count of representatives realizing it are different data. Here the two multiplicities 2 and 18 become different erasure exponents even when the abstract majority geometry is unchanged. This is a finite order/tournament model, not a statement about BSD rank.

```js
const med=(a,b,c)=>(a&b)|(a&c)|(b&c);
const perm=s=>s.length?[...s].flatMap((x,i)=>perm(s.slice(0,i)+s.slice(i+1)).map(w=>x+w)):[""];
const prod=(...A)=>A.reduce((u,v)=>u.flatMap(x=>v.map(y=>x+y)),[""]);
const bits=s=>{const names=[...s].sort();let b=0,k=0;for(let i=0;i<names.length;i++)for(let j=i+1;j<names.length;j++,k++)if(s.indexOf(names[i])<s.indexOf(names[j]))b|=1<<k;return b;};
const results=[];
for(const tail of [[""],["uv","vu"]]){
const F=prod(["ef","fe"],tail),B=prod(["acbd"],F).map(bits);
function round(A){const R=new Set(A);for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)R.add(med(A[i],A[j],A[k]));return [...R];}
let by=[0,0,0];
for(let s=0;s<1<<F.length;s++)for(let l=0;l<1<<F.length;l++) {
 const A=[B[0],...F.flatMap((w,i)=>[...(s>>i&1?[bits((i%2?"ab":"ba")+"cd"+w)]:[]),...(l>>i&1?[bits((i%2?"dca":"cad")+(w.startsWith("ef")?"efb":"fbe")+w.slice(2))]:[])])];
 const R=round(A),T=round(R);
 if(B.every(x=>R.includes(x)))by[0]++;else if(B.every(x=>T.includes(x)))by[1]++;else by[2]++;
 if(!B.every(x=>T.includes(x))&&B.every(x=>round(T).includes(x)))throw Error("late recovery");
}
results.push(by);
}
if(JSON.stringify(results)!=="[[4,0,12],[36,32,188]]")throw Error(JSON.stringify(results));
console.log(results); // [one round, exactly two rounds, never]
```
