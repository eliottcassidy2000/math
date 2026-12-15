# Actual prime gaps cannot cool at a uniform depth; two hot edges have an exact collision

This connects [the dominant-pulse result on actual primes](https://github.com/eliottcassidy2000/math/commit/77b29549cf5a3e5948af00b58cc9dbf18b7a59a3), [the inward-driver read](https://github.com/eliottcassidy2000/math/blob/f5a7cc9e30b65cbe12509255fdfe1c44d8728c34/research/weil_gilbreath_actual_penultimate_rail_prefix_budget.md) and [the fixed-wheel top-height obstruction](https://github.com/eliottcassidy2000/each-problem/blob/ff56eebbed629b4f06f90e2fc9c301dd8f1867e4/gilbreath/prime-wheel-binary-top-height-hull-word-language.md). The first two conclusions are **unconditional**; only the exact prescribed-height assertion in the third section uses a conjecture.

Let F be the adjacent absolute-difference operator. Use half-gaps of odd consecutive primes as its input; all depths below are counted from this row, not from the original prime row.

## Actual prime tape: unbounded at every fixed depth

For x=(x₁,…,x_k) with entries in [0,B], let A_t be the sum of the left endpoint heights of F^j x for 0≤j<t. Each summand is at most B by contraction of the maximum. The left boundary on a tape beginning M,x₁,…,x_k is exactly M−A_t through t=k provided M>kB: at every fold its hot parent is still larger than the driver. More sharply the condition M≥A_t guarantees the formula through that t, including equality. The same is true for the right endpoint with the right-driver sum C_t.

By [Pintz, *On the ratio of consecutive gaps between primes*, Theorems 1 and 1′](https://arxiv.org/pdf/1406.2658#page=11), each fixed k has arbitrarily late, actual consecutive-prime blocks with an endpoint gap M whose ratio to the maximum B of the k adjacent gaps is at least c(k)L(N), where
```
L(N) = log N · log₂ N · log₄ N / (log₃ N)^2
```
and N is the prime-index scale in that theorem. This is unchanged by using half-gaps. The corresponding height F^k is at least M−kB, and at least M(1−k/[c(k)L(N)]) for sufficiently large N. In particular, since B≥1, the height is ≫_k L(N) on such witnesses. Thus **every fixed-depth row has unbounded heights arbitrarily far to the right**, not just sporadic wheel-admissible synthetic examples.

The earlier single-pulse result already gives qualitative persistence on genuine primes. Here the edge proof isolates the linear kB cost (not the Fibonacci guard needed for a whole Pascal pattern), and the quantitative one-sided Pintz theorem supplies the stated prime-index growth. A uniform cap or uniform binary cooling of the infinite odd-prime tail is impossible. A *finite prefix* can cool, and a position-dependent bound on the wall remains possible.

## Two hot edges: shared top driver cancels

Take the gap window (L,x₁,…,x_k,R) with min(L,R)>kB. After k folds, the two remaining heights are L−A_k and R−C_k, so the first merger is exactly
```
|L−R−(A_k−C_k)|,       |A_k−C_k| ≤ (k−1)B.
```
The highest-depth cold driver F^(k−1)x is the same scalar from either side, and cancels in A_k−C_k. Each of the k−1 remaining paired differences is in [−B,B]. The bound is sharp on nonnegative cold inputs: x=(B,0,…,0) gives A_k−C_k=(k−1)B. Thus the winner at the merger is certified by the signed gap difference whenever |L−R|>(k−1)B. If the difference is smaller, knowing they are both huge does not certify the merger's height or winner.

[Pintz, Theorem 2](https://arxiv.org/pdf/1406.2658#page=11) gives, for each lower bound on k, some fixed k at least that large and arbitrarily late true consecutive-prime windows where both exterior gaps dominate the intervening gaps by an unbounded ratio. Hence these exact two-sided mergers occur on actual primes at arbitrarily selected minimum depths. This does **not** assert every k for paired windows or that either the exterior difference or the intervening driver difference is small there.

## Conditional: prescribe an exact height on genuine consecutive-prime blocks

Assume [Dickson's admissible linear-forms conjecture, as stated by Maynard](https://doi.org/10.1112/S0010437X16007296). Fix H≥1 and D≥1. Form D+2 half-gaps all equal to B, except one of size B+H. At an endpoint the first fold is a single endpoint H followed by zeros (or its reflection). At an interior gap the first fold is an adjacent H,H doublet. After D more folds it produces H exactly when the two adjacent bit positions lie on opposite sides of the Lucas-submask indicator for D. If D is not 2^a−1, there is at least one such adjacent pair, since the mask touches an endpoint and is not the all-one word. If D=2^a−1, no single interior bump works, but the endpoint bump still works.

To make this a consecutive-prime block, choose B divisible by every prime ≤D+3. The D+3 endpoint offsets are 2jB plus either 0 or 2H depending on whether the marked gap precedes the endpoint. For such small primes this uses at most two classes, and just one mod 2. For larger primes admissibility follows by cardinality. For every integer offset in the inclusive span not a target endpoint, choose a different prime larger than the span and impose by CRT that this interloper is divisible by its assigned prime. At an assigned prime, none of the target endpoint forms has residue zero (the nonzero offset difference has magnitude smaller than the prime). At all other primes, the common CRT coefficient is invertible and the original admissibility persists. Dickson applies to the shifted linear forms in the CRT progression, producing infinitely many all-prime tuples; take them sufficiently far out so every imposed divisor makes its interloper composite. Thus H occurs *exactly* at the designated depth D+1 of the actual half-gap table on infinitely many genuine blocks, under Dickson. Zero also has such realizations by taking the same construction with no bump and all first differences zero.

This conditional claim is stronger in a different direction than unbounded fixed-depth heights: it hits a prescribed finite height. It neither says cooling fails at the prime-2 wall nor makes a probabilistic assumption about where its ancestor cone encounters these patches.

## Arithmetic replay

The code checks the merger and its sharp deterministic bound on 3,600 synthetic tapes, plus 4,128 interior bump/Lucas placements and 384 endpoint placements. The prime existence statements come from the cited theorems or the explicitly labeled conjecture, not from these checks.

```js

function track(a){
 let z=a.slice(),A=0,B=0;
 while(z.length){A+=z[0];B+=z.at(-1);z=z.slice(1).map((x,i)=>Math.abs(x-z[i]));}
 return [A,B];
}
function apex(x){while(x.length>1)x=x.slice(1).map((z,i)=>Math.abs(z-x[i]));return x[0];}
let n=0,m=0,seed=4; const rand=d=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%d;
for(let k=1;k<=60;k++)for(let s=0;s<60;s++){
 const b=1+rand(200), x=Array.from({length:k},()=>rand(b+1));
 const L=k*b+1+rand(4000),R=k*b+1+rand(4000),[a,c]=track(x);
 if(Math.abs(a-c)>(k-1)*b||apex([L,...x,R])!==Math.abs(L-R-a+c))throw Error("paired collision");
 const sharp=track([b,...Array(k-1).fill(0)]);
 if(sharp[0]-sharp[1]!== (k-1)*b)throw Error("sharp");
 n++;
}
for(let D=1;D<=96;D++)for(const H of [1,2,7,20]){
 const B=2310, x=[B+H,...Array(D+1).fill(B)];if(apex(x)!==H)throw Error("endpoint");
 for(let u=0;u<D;u++)if(Boolean((u&D)===u)!==Boolean(((u+1)&D)===u+1)){
   const y=Array(D+2).fill(B);y[u+1]+=H;
   if(apex(y)!==H)throw Error("interior");m++;
 }
}
console.log({n,m});
```
