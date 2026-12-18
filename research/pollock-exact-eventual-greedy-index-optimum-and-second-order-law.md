# Every least-total-index figurate representation is greedy above a finite threshold

This sharpens the leading-order [distinct greedy tail theorem](https://github.com/eliottcassidy2000/math/blob/4a1f2bfe1b7bd2025e4c59010b721b1eadea5ea2/research/riemann-pollock-distinct-prescribed-target-greedy-tails.md). It answers a different question from the completed [growing ladder](https://github.com/eliottcassidy2000/math/blob/c15a96888527be9322f9ee4bc5f76d85a561aae6/research/pollock-cubic-ladder-second-discarded-right-flush-prescribed-tail.md): what must a representation that minimizes **the sum of its indices** do? There is no fixed bound on the number of terms here.

Let f be any of the five Pollock cubics, f(n)=a n³+O(n²), a>0, with f(0)=0. Write S(N) for the least sum of positive indices among representations of N with distinct indices. Use S(0)=0. Let n be the greatest index with f(n)≤N, r=N−f(n). Define the marked next index k:

    k=n       if r has a distinct representation, including r=0;
    k=n−1     otherwise.

Put R=N−f(k). **For all sufficiently large N, every minimizer contains k, and S(N)=k+S(R).** Thus the greedy choice of the largest *feasible* next index is not merely an index-budget approximation. The feasibility mark for distinctness is exactly a finite set of small excluded remainders. If repetitions are allowed the exact rule is k=n eventually.

## Why exact greediness follows

We use the previous finite tail results as inputs: all sufficiently large values have a distinct representation, and its total index is at most (x/a)^(1/3)+O((1+x)^(2/9)). All five index sequences are strictly increasing and discretely convex from zero (immediate from their forward second differences). For fixed total index U between m and 2m, among any indices each ≤m, their total figurate value is at most f(m)+f(U−m). Indeed transfer a unit of index from a smaller positive index to a larger one, decreasing the former to zero or increasing the latter to m; convexity never decreases the value. This upper bound permits repeated indices, so it also applies to distinct ones. For U<m the analogous bound is f(U)<f(m).

If r is feasible, all indices in its representation are O(n^(2/3))<n, so appending n is legal. If it is infeasible no representation can contain n, since the leftover would represent r. In this second case r belongs to a fixed finite list, so R=N−f(n−1) is asymptotic to 3a n² and is distinct-representable with indices smaller than n−1. Thus k is in fact the largest feasible index, and both cases have 0≤R≤O(k²).

Suppose a minimizing representation used only indices ≤m=k−1 and had total index U. The preceding greedy candidate has cost at most k+(R/a)^(1/3)+O(k^(4/9)), so U<2m for large k. Convexity then forces

    U ≥ m + ((N−f(m))/a)^(1/3) − O(1).

The remainder in this expression is R+f(k)−f(k−1). Uniformly over R≤C k², adding that increment increases the cube root by at least c k^(2/3), for some c>0. This dominates the allowed O(k^(4/9)) error and the loss of one unit in the leading index. Therefore the smaller-largest-index representation cannot minimize. Remove k; every representation of R uses only smaller indices, yielding the exact recurrence. For repeats, every small remainder can be represented with f(1)=1 and the distinct tail bound still supplies the upper estimate for larger remainders.

## Exact second-order envelope and its distribution

Convexity without a cap gives S(x)≥(x/a)^(1/3)−O(1). With the greedy upper bound and the exact recurrence this yields the uniform asymptotic

    S(N) = k + (R/a)^(1/3) + O((1+R)^(2/9)).

Normalize E(N)=[S(N)−(N/a)^(1/3)]/(N/a)^(2/9). Then liminf E=0 (take N=f(n)) and limsup E=3^(1/3) (take N=f(n+1)−1). For uniformly sampled integers through X the limiting cumulative distribution is

    0                 for t<0,
    t³/3              for 0≤t≤3^(1/3),
    1                 for t>3^(1/3).

In fact the uniform CDF error is O(X^(−2/27)). In each complete cell f(n)≤N<f(n+1), all but O(1) offsets use k=n. For those offsets E differs from (R/(a n²))^(1/3) by O(n^(−2/9)), and the latter is a uniform integer grid in the cubic coordinate, with endpoint 3+O(1/n). The limiting CDF is globally Lipschitz, so the error per cell, weighted by its length O(n²), is O(n^(2−2/9)), plus the bounded exceptions and rounding. The last incomplete cell contributes O(X^(2/3)) points. Divide the sum by X. Finite unrepresentable small N can be omitted without affecting the estimate.

**The rejected remainders are arithmetically visible even at high height.** For every family r=2 is impossible with distinct indices (the only positive value ≤2 is 1), so N=f(n)+2 has k=n−1 and asymptotically the full second-order penalty 3^(1/3). With repetition its optimal cost is exactly n+2 eventually. Thus changing distinctness can move the second-order cost from zero to its maximal limit even though the two target integers differ from f(n) by only 2.

Archive transfers: the [Ferrers marked quotient](https://github.com/eliottcassidy2000/math/commit/df4f31b77e2b8fd890eedb51aee267ebbd3a7fcf) motivates retaining the boundary mark as well as quotient and remainder; the [998001 carry atlas](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1) motivates a finite exceptional carry that survives at arbitrarily large leading digits; the [aliquot landing cutoff](https://github.com/eliottcassidy2000/math/commit/ef2c71a010b254eedd897624638d0fa9cd5d861c) suggests comparing the next largest feasible branch rather than guessing from its leading order. The proofs use exact positive-index feasibility, but not a new fixed-summand theorem.

## Exact finite illustrations

For each N=f(50000)+2 the replay constructs a distinct representation using index 49999 and verifies by convexity that no representation with largest index ≤49998 can be as cheap as this witness. The lower bound counts even representations with repeats; the upper witness uses distinct indices. The asymptotic theorem above does not depend on this finite test.

```js
const rows=[
 ["tetrahedral",n=>n*(n+1)*(n+2)/6,13,559],
 ["octahedral",n=>n*(2*n*n+1)/3,16,3256],
 ["cube",n=>n*n*n,20,12759],
 ["icosahedral",n=>n*(5*n*n-5*n+2)/2,21,22703],
 ["dodecahedral",n=>n*(9*n*n-9*n+2)/2,21,63165]
];
function build(f,H,A,R){
 const chosen=[];
 while(R>=A+f(H+1)){
  let j=H+1;while(f(j+1)<=R-A)j++;
  chosen.push(j);R-=f(j);
 }
 const D=new Map([[0,[]]]);
 for(let j=1;j<=H;j++)for(const [x,w] of [...D])if(x+f(j)<=R&&!D.has(x+f(j)))D.set(x+f(j),[...w,j]);
 if(!D.has(R))throw Error("tail");
 return chosen.concat(D.get(R));
}
for(const [name,f,H,A] of rows){
 const n=50000,N=f(n)+2,k=n-1;
 const rep=[k,...build(f,H,A,N-f(k))],S=rep.reduce((s,x)=>s+x,0);
 if(f(1)!==1||f(2)<=2||new Set(rep).size!==rep.length||
    rep.reduce((s,x)=>s+f(x),0)!==N||S>=2*(k-1)||f(k-1)+f(S-(k-1))>=N)
  throw Error([name,rep]);
 console.log({name,largest:k,certificate:S,rep});
}
```
