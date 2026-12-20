# Complete trusted-XOR table for noisy balanced eight-lane zero tests

Use the even code E of length eight from [the actual consecutive-prime saturation](https://github.com/eliottcassidy2000/math/blob/c25c1ec738db25554b2d6182246e2257476f1469/research/erdos-gilbreath-balanced-two-panel-rank-residue-saturation.md). Raw sites are read at most once (cap s); at most t raw replies are false; trusted reports are linear XORs of the actual word. The task is zero versus nonzero. Extend [Gauss's two-lie result](https://github.com/eliottcassidy2000/math/blob/1b2b10f910c04861eb88d45a2d0f8128fab0d9b6/research/gauss-gilbreath-balanced-two-lie-trusted-xor-tradeoff.md) to every t and s, including arbitrary adaptive interleaving of raw and trusted reports.

```
t    adaptive pools, s=0,...,8      fixed pools, s=0,...,8
0    7 6 5 4 3 2 1 0 0              7 6 5 4 3 2 1 0 0
1    7 7 6 5 4 3 2 1 1              7 7 7 6 6 5 4 3 3
2    7 7 7 6 6 5 4 3 3              7 7 7 7 7 6 6 6 6
3    7 7 7 7 6 6 5 4 4              7 7 7 7 7 7 7 6 6
4    7 7 7 7 7 6 6 6 6              7 7 7 7 7 7 7 7 7
5    7 7 7 7 7 7 6 6 6              7 7 7 7 7 7 7 7 7
6    7 7 7 7 7 7 7 6 6              7 7 7 7 7 7 7 7 7
7+   7 7 7 7 7 7 7 7 7              7 7 7 7 7 7 7 7 7
```

## Exact reduction to an off-center ball

For s<8 let V=F2^s; for s=8 let V=E. Write d(s,y,t) for the largest dimension of a subspace W of V such that every nonzero w in W has Hamming distance greater than t from y. Then
```
adaptive(s,t) = 7 - min_{0<=wt(y)<=t} d(s,y,t);
fixed(s,t)    = 7 - d(s,0,2t).
```
In the s=8 case the transcript y ranges over all binary words, not just even words. Coordinate permutation invariance reduces the scan to one y of each weight. For t>=8 there is no useful raw info.

**Lower bound, even with interleaving.** Pad the protocol by reading unused raw coordinates at the end if necessary, without changing the decision, until it reads exactly s. On x=0, force the raw answers to be any specified sequence y of weight at most t, while all trusted answers are zero. This determines the named raw sites, in query order, and the trusted report matrix on this path. If x!=0 is in its kernel and its projection lies within distance t of y, it follows the identical transcript and makes the decision fail. The kernel therefore projects injectively (zero is within the ball), and the projected subspace avoids the ball off zero. Since k reports leave dimension at least 7-k, the bound follows for each y. This argument is about the transcript on a specified truthful **word**, not necessarily a truthful raw transcript. The fixed lower bound instead uses intersection of radius-t balls about zero and a projected rival.

**Upper bound.** Take any s named raw reads first. Reject if |y|>t. Otherwise choose an optimal W for that y. Lift W linearly to E by filling one omitted parity anchor and setting the other omitted coordinates to zero (for s=8 no lift is needed). Trust a basis of the annihilator of that lifted subspace, as forms on E. Any positive check rejects; if all are zero, the raw distance excludes every nonzero word in the kernel. For fixed pools do the same with the ball of radius 2t around zero and decode by checking whether the raw transcript has weight at most t and all trusted bits are zero. Thus adaptive raw site choice and interleaving do not improve on selecting trusted forms once after the raw transcript.

The full-raw three-lie row shows why checking only y=0 can be inadequate. There the avoidance dimension is four, but it is only three for a raw singleton e_i. If a hypothetical four-dimensional kernel has x_i identically zero, its punctured length-seven code would have 15 nonzero words of weight at least four; their total weight 60 exceeds 7*8. If x_i is active, its punctured kernel slice x_i=0 is a dimension-three even code with seven nonzero words of weight at least four. Equality in the weight sum forces every column to be active, so the x_i=1 coset has mean punctured weight 7/2. Avoiding the ball of radius three about e_i demands every punctured word of that coset have weight at least five, a contradiction. This explains the fourth pool without enumerating words for the lower bound.

Archive links: [pair-supported covers](https://github.com/eliottcassidy2000/abstract-structures/blob/ad0be4a6c3ef08de3749061d5aff67dd08871e5b/concepts/exact-vs-noisy-traces/pair-support-multicover-fractional-cover-and-integrality.md) encode raw-only noise, not trusted kernels; [circular-run contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md) motivates preserving labeled transcripts when replacing an interleaved protocol by a quotient; the [Euler-conditioned complement split](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) is a different code and cannot inherit these even-space dimensions by matching the width. The result applies to the saturated balanced prime fibers, not to arbitrary later prime windows or the integer Gilbreath wall.

## Replay

Enumerate each basis in reduced echelon order (the leading bit is the highest coordinate, previous leading bits are excluded from later rows). Check only newly added cosets upon adjoining each row. Every partial basis already passing the ball condition is a valid subspace.

```js
const pc=Array.from({length:256},(_,i)=>i.toString(2).replace(/0/g,"").length);
function cap(r,t,even,y,fixed){
 let best=0,example=[];
 function visit(p,piv,W,basis){
  if(basis.length>best){best=basis.length;example=basis.slice()}
  if(basis.length+r-p<=best)return;
  for(let j=p;j<r;j++){
   const mask=((1<<j)-1)^piv;
   for(let z=mask;;z=(z-1)&mask){
    const v=(1<<j)|z;
    if((!even||!(pc[v]&1))&&W.every(x=>pc[(x^v)^y]>t)){
      visit(j+1,piv|(1<<j),W.concat(W.map(x=>x^v)),basis.concat(v));
    }
    if(!z)break;
   }
  }
 }
 visit(0,0,[0],[]);
 return {dim:best,example};
}
function row(t){
 let adapt=[],fixed=[];
 for(let s=0;s<=8;s++){
  let cases=[];
  for(let j=0;j<=Math.min(s,t);j++)
   cases.push(cap(s,t,s===8,(1<<j)-1).dim);
  adapt.push(cases);
  fixed.push(7-cap(s,Math.min(2*t,8),s===8,0).dim);
 }
 return {adapt,fixed,counts:adapt.map(xs=>7-Math.min(...xs))};
}
const A=["765432100","776543211","777665433","777766544","777776666","777777666","777777766","777777777"],
      F=["765432100","777665433","777776666","777777766","777777777","777777777","777777777","777777777"];
for(let t=0;t<8;t++){
 const r=row(t);
 if(r.counts.join("")!==A[t]||r.fixed.join("")!==F[t])throw Error(t);
}
```
