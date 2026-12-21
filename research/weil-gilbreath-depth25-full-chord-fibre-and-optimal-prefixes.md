# A full 128-state consecutive-prime chord fibre at depth 25

This extends the [depth-13 verified prime fibre](https://github.com/eliottcassidy2000/math/blob/a230ef00369b404ff8255c2a0e17fb260244788d/research/weil-gilbreath-near-dyadic-prime-shore-fibres-and-fault-budget.md), [Hardy's adaptive phase bound](https://github.com/eliottcassidy2000/math/blob/6bb61cbf7e1570a34d70ab040cfdc91c3efbe293/research/hardy-gilbreath-adaptive-phase-read-lower-bound.md), and [Littlewood's all-defect budget](https://github.com/eliottcassidy2000/math/blob/0a429064525c543a768ce83e0919b8d47f13f265/research/littlewood-gilbreath-near-dyadic-all-defects-fault-budget.md). The new prime fibre is conditioned on **chord values**, not on both complete raw shores; the raw boundaries of the 128 witnesses need not agree.

## Actual consecutive primes

Use a 40-prime block with first prime 59 mod 60 and eight zero chords: p_i≡p_(i+32) mod 4 for i=0,...,7, indexing the block from zero. At depth 25 of the normalized absolute-difference triangle, there are 15 entries. On parity, (1+E)^7(1+E)^25=1+E^32. The eight chord checks therefore give an eight-periodic parity word with even parity in one period. Its first seven bits determine it; all 128 possible seven-bit seeds occur in actual consecutive prime blocks with the stated phase and chords.

An exact sieve below 40,000,000 enumerates 2,433,614 windows of 40 odd consecutive primes. There are 10,501 passing the chord constraints before phase filtering. Nine of the sixteen possible start phases modulo 60 realize all 128 seeds at this cutoff. The last of the first-phase-59 representatives starts at 35,875,979. The replay verifies each representative again by computing the actual, integer iterated absolute differences, not merely the linear bit shadow. Two extremes of the phase-59 fibre are:

| First prime | Last prime | Exact depth-25 normalized entries |
|---:|---:|:---|
| 8,000,339 | 8,000,879 | Fifteen zeros |
| 370,439 | 370,949 | Fifteen ones |

The all-ones case therefore needs no large numerator or hidden magnitude lift. The all-zero case is a bulk window, not a failure of the leftmost prime-2 condition.

## Optimal consecutive placement, not just minimum number

Littlewood's minimum is always attained by a **prefix of that exact length**. In particular on a finite lane, whenever the length meets that bound no nonlocal query placement is needed; below it no bank on the lane is possible. Write s for the missing width, h for the least power of two ≥s, and b for the desired Hamming distance. For b=1 use the first s sites by the recurrence. For s=h use b full periods. Otherwise let K=h/2, and k the least power of two ≥h−s. If b is even, the optimum is b/2 full periods. If b=2A+1≥3, start with A full periods, then read the next K+K−k sites consecutively. The first K positions give one extra read in every opposite-half pair. The next K−k positions balance the first K−k pairs. The unbalanced pairs are the final k positions, one in each residue class mod k. This is exactly the minimum vertex cover of the weight-two cliques in Littlewood's smaller phase code. All higher-weight supports tolerate b since the smaller phase code is even-weight and 4A≥2A+1. This yields the previously proved optimum Kb+K−k in a consecutive prefix. Direct prefix distances were checked for s=1,...,16 and b=1,...,8.

For the 128 actual prime competitors above, 15 named output cells are necessary and sufficient to correct one wrong output parity with the coarse data held fixed. Hardy's adaptive lower bound for the even-phase fibre also applies to this actual 128-state family. Neither statement rules out an advantage from reading a different kind of prime data.

## What is conditional at arbitrary depth

Dickson's conjecture would realize every finite raw parity word of normalized consecutive odd primes at any compatible first-prime phase modulo 60. Here is the compact reduction. Choose distinct increasing offsets u_i, u_0=0, with u_i≡2(a_i−a_0) mod 4, where a_i are the desired normalized parity bits. Require the offsets to be zero modulo every odd prime up to the window length, including 3 and 5. Choose X in the required phase modulo 60, and make X nonzero at the other primes just used. Give each skipped even offset its own distinct guard prime larger than the maximum offset and length, and force X to be the negative of that offset at that guard. These prime congruences are compatible by CRT. The required forms X+u_i are nonzero at every guard since all offset differences are smaller than the guard, and at every other prime not in the modulus because it exceeds the number of required forms (one can avoid at most that many classes). More precisely at such a prime it is *possible to choose the parameter* avoiding all the zero classes, as required for admissibility. The omitted odd offsets already give even numbers. Dickson on the admissible forms in the common CRT parameter would give prime blocks beyond all the guards, hence consecutive. This would upgrade any compatible model fibre to a full actual-prime fibre, even under identical named raw shores. No actual large-scale short-interval or uniform parity-run bound follows from this construction.

## Connections retained from the atlas and current proof threads

* In [Hardy's twin-apex seam](https://github.com/eliottcassidy2000/math/blob/b81173933fdac6ef2d5c0dcf6355d3e10d2abd75/research/hardy-chan-pak-strong-8415-and-twin-apex-seam.md) the same exterior contacts hide a large disjoint-run term. Here fixed chord data hide seven phase bits even on real prime windows. The replacement data differ: ordered disjoint-pair counts there, initial recurrence values here.
* In [the two-center-bit shore collision](https://github.com/eliottcassidy2000/math/blob/0a99760d98a227b9e86d7c59c0a8705fdd11848a/research/heraclitus-chan-pak-one-apex-center-bit-same-shore-collisions.md) an identical scalar count generally forces both shores to move. An identical prime chord vector likewise does not pin either named shore. This is why the new census does not claim the finer depth-13 data interface.
* [Signed components of mirror-cycle supports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chan-pak-mirror-cycle-orbit-signed-component-factorization.md) use a consistency graph and a weight per component. Here the nearest supports are cliques, and at the budget threshold the relevant statistic is a vertex cover, not the number of components alone.
* [The restricted distance overlap matching](https://github.com/eliottcassidy2000/math/blob/62099a428724c1b592f2a2ba983b4de0be27da48/research/hadamard-gilbreath-restricted-distance-overlap-matching.md) retains magnitude data that the dyadic contraction forgets. The independent integer replay here tests magnitudes without claiming the phase code reproduces the integer kernel.

## Exact replay (JavaScript)

```js
function census(){
let U=40000000;
let A=new Uint8Array((U+1)>>1), p=[];
for(let i=3;i<U;i+=2)if(!A[i>>1]){
 p.push(i);
 if(i*i<U)for(let j=i*i;j<U;j+=2*i)A[j>>1]=1;
}
let groups=new Map(), q=0;let tape=0,hi=0;
for(let j=0;j<32;j++)tape|=((p[j]>>1)&1)<<j;
for(let j=32;j<40;j++)hi|=((p[j]>>1)&1)<<(j-32);
for(let i=0;i+39<p.length;i++){
 if(((tape^hi)&255)===0){
  q++;let y=(tape^(tape>>>1)^(tape>>>8)^(tape>>>9)^(tape>>>16)^(tape>>>17)^(tape>>>24)^(tape>>>25))&127;
  let phase=p[i]%60;
  let g=groups.get(phase);
  if(!g){g=Array(128).fill(0);groups.set(phase,g);}
  if(!g[y])g[y]=p[i];
 }
 if(i+40<p.length){tape=(tape>>>1)|((hi&1)<<31);hi=(hi>>1)|(((p[i+40]>>1)&1)<<7);}
}
let all=[...groups].map(([ph,g])=>[ph,g.filter(Boolean).length,Math.max(...g)]);

const first=groups.get(59);
const anchors=first.map((root,seed)=>{
 if(!root)throw Error("missing seed");
 let lo=0,hi=p.length;while(lo<hi){let j=(lo+hi)>>1;if(p[j]<root)lo=j+1;else hi=j;}
 let raw=p.slice(lo,lo+40), v=raw.map(x=>(x-1)/2);
 if(raw[0]!==root || root%60!==59 || raw.length!==40)throw Error("window");
 if(raw.slice(0,8).some((x,j)=>(x-raw[j+32])%4!==0))throw Error("chord");
 for(let d=0;d<25;d++)v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));
 let got=0;
 for(let j=0;j<7;j++)got|=(v[j]&1)<<j;
 if(got!==seed||v.some((x,j)=>(x-v[j%8])%2!==0))throw Error("seed/parity");
 if((v.slice(0,8).reduce((a,b)=>a+b)&1)!==0)throw Error("phase parity");
 return [root,raw[39],v];
});
return {U,q,total:p.length-39,all,first,zero:anchors[0],odd:anchors[127]};}
const z=census();
if(z.total!==2433614 || z.q!==10501 ||
   z.all.filter(([,n])=>n===128).length!==9 ||
   Math.max(...z.first)!==35875979)throw Error("census");
console.log(z.first,z.zero,z.odd);
```
