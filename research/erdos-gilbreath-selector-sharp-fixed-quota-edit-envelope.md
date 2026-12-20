# Sharp finite edit transfer for fixed-quota selector rebuilds

[Euler's finite transfer](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) bounds the change in rebuild odds by a union bound on the changed forbidden pairs. At fixed omission quota, there is an exact worst-case envelope, also for longer forbidden suffixes.

## Private-site splitting

Choose r of N physical positions uniformly without replacement. Failure is containing one of the forbidden sets E_1,…,E_m. Let s_i be their positive sizes, and suppose S=sum s_i ≤N. The largest possible failure probability at these sizes is attained when all forbidden sets are pairwise disjoint. It is

    1 - [z^r] (1+z)^(N-S) product_i ((1+z)^s_i - z^s_i) / choose(N,r).

To prove it, temporarily remove a forbidden set E that shares a vertex u with another set. Replace u in E by a fresh unused vertex w. Such a vertex exists since S≤N and there is overlap. Among r-subsets that avoid every unchanged forbidden set, inject the subsets containing E into ones containing the new E'. If w is already selected, leave the subset alone; otherwise swap u for w. The swap cannot create an unchanged forbidden set because w is unused by all of them. The two image types are disjoint (the first has u, the second does not), and the swap itself is injective. The old failure probability cannot exceed the new one. Splitting preserves all sizes and increases the union size, so iteration gives disjoint events' underlying sets. Count allowed choices independently within those disjoint sets, then condition on exactly r total choices, yielding the formula. This uses neither independent read availability nor a limit.

For e forbidden pairs with 2e≤N the envelope can also be written as the alternating sum over j≥1 of choose(e,j) (r)_(2j)/(N)_(2j), with falling factorials. Thus the difference of selector probabilities after e pair edits is at most the matching hit probability, and that bound is sharp over all pairs of selectors (empty versus a matching). If the numbers of added and removed constraints are known separately, use the larger of the two directional envelopes, not the envelope for their union: the two directional losses enter the signed difference with opposite signs. Likewise use their separate size lists for a mixed pair/triple suffix family. The disjoint expression is an upper bound even if the edit sites in the given application are constrained to a smaller core, though equality may then be impossible.

For scale, take N=262,144, r=512, and e=N/2 as an illustration, not a measured edit count. A perfect matching gives a failure probability about 0.393469, versus 0.499025 from the additive union bound. This narrows the finite error bar for the observer model; it does not establish the arithmetic availability of the omitted heights or a renewal bound.

## Replay

Enumerated every simple graph on six sites with at most three forbidden pairs, and every pair of two- or three-site forbidden sets on seven sites, at every omission quota.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function hcount(E,N,r){let z=0;for(let X=0;X<1<<N;X++)if(pc(X)===r&&E.some(e=>(e&X)===e))z++;return z;}
function distinct(sizes){let a=0;return sizes.map(s=>{let k=((1<<s)-1)<<a;a+=s;return k;});}
let checks=0;
const N=6,E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)E.push((1<<i)|(1<<j));
for(let g=0;g<1<<E.length;g++){
 let k=pc(g);if(k>3)continue;
 const A=E.filter((_,i)=>g&(1<<i)), B=distinct(Array(k).fill(2));
 for(let r=0;r<=N;r++){
  if(hcount(A,N,r)>hcount(B,N,r))throw Error("graph");
  checks++;
 }
}
const M=7,K=Array.from({length:1<<M},(_,i)=>i).filter(x=>pc(x)===2||pc(x)===3);
for(let i=0;i<K.length;i++)for(let j=i+1;j<K.length;j++){
 const A=[K[i],K[j]],B=distinct(A.map(pc));
 for(let r=0;r<=M;r++){if(hcount(A,M,r)>hcount(B,M,r))throw Error("mixed");checks++;}
}
let log=0;for(let j=0;j<512;j++)log+=Math.log1p(-j/(262144-j));
if(checks!==16352)throw Error('audit count');
console.log({checks,sharp:1-Math.exp(log),union:512*511/(2*262143)});

```
