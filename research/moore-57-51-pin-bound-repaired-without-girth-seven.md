# The degree-57 lower bound of 51 survives, without assuming girth seven

[Shannon’s overlap-credit calculation](https://github.com/eliottcassidy2000/math/blob/e0c198d084351e23856cca3fdc01e9bc6bcf4e81/research/moore-guard-overlap-credit-degree57-lower-bound.md) gives a useful residual average-degree lower bound after a mix of moved and unchanged pins. Its last girth bound needs a correction: a graph with no hexagon can still contain pentagons. The weaker, valid nonbacktracking bound leaves exactly one family of candidates. The overlap identity then forces **all fifty moved vertices to be siblings**, contradicting hexagon-freeness. Thus at least 51 pins really are needed, conditionally on existence of the degree-57 graph.

## The valid upper constraint from three-edge paths

In a graph with girth at least five and no hexagon, each ordered pair is joined by at most one nonbacktracking path of length three, and adjacency excludes such a path. Two different three-edge paths, if they share their first or last edge, create a square; an internal vertex shared in opposite order creates a triangle. If their interiors are disjoint they create a hexagon. Thus a residual graph with r vertices and average degree A has at most r(r−1−A) such paths.

For minimum degree at least two, their number is at least r A(A−1)². One direct proof starts with a uniformly random directed edge and performs two uniform nonbacktracking steps. The uniform directed-edge distribution is stationary. Entropy of the path is log(r A)+2 E[log(deg(X)−1)], where X is degree-biased. Convexity of x log(x−1) for x≥2 bounds this expectation below by log(A−1). Comparing entropy to log of support size gives the claim. Consequently the correct bound is
```
r ≥ 1 + A + A(A−1)² .
```
It omits the length-two term of the girth-seven inequality, exactly because a length-two path may share endpoints with a length-three path via a pentagon.

## The last candidate family collapses to one root

Use Shannon's notation: m moved pins, u unchanged, k=m+u, L=3250−58m−u, and Δ=r−L=Σ(t_w−1) for t_w the number of moved centers adjacent to a deleted neighbor w. The overlap identity is Σ binom(t_w,2)=binom(m,2). The residual degree lower bound is the larger of 57−k and 57−m−57u/r+(57−k)Δ/r. Rerun the finite arithmetic screen with the valid inequality above. It excludes all budgets k≤49 and at k=50 leaves only
```
m=50, u=0, 399 ≤ r ≤ 413, hence 49 ≤ Δ ≤ 63.
```
Let t be the largest deleted-neighbor multiplicity. The overlap identity gives 1225≤tΔ/2, so t≥39. If t≤49, fix a neighbor w attaining t. Any other neighbor can be adjacent to at most one of w's t moved centers, or two would have two common neighbors. Thus every remaining multiplicity is at most 51−t, and the total overlap would be at most
```
binom(t,2) + (51−t)(64−t)/2 .
```
The quadratic increases for 39≤t≤49 and is only 1191 at 49. This contradicts 1225. Therefore t=50 and all moved centers are neighbors of w. There are seven unchosen sibling branches in the root chart. Each leaf belongs to exactly one branch by girth five, and every pair of unchosen branches has a perfect leaf matching by the diameter-two common-neighbor property. Two matching edges between any two of these branches give an induced hexagon with their two hubs. Hence no admissible k=50 residual can be hexagon-free.

## Corrected integer replay

```js
function calc(d){const n=d*d+1;for(let k=0;k<=d-2;k++){const cand=[];
for(let m=0;m<=k;m++){const u=k-m,rlo=n-m*(d+1)-u;
const rhi=n-m-(m?Math.ceil(m*d*d/(d+m-1)):0)-u, ls=[];
for(let r=Math.max(1,rlo+Math.max(0,m-1));r<=rhi;r++){
 const x=Math.max((d-k)*r,(d-m)*r-d*u+(r-rlo)*(d-k)),a=BigInt(x),b=BigInt(r);
 if(b*b*b+a*b*b+a*(a-b)*(a-b)<=b**4n)ls.push(r);
}
if(ls.length)cand.push([m,u,ls[0],ls.at(-1)]);}
if(cand.length)return [d,k,cand];}return[d,null];}
console.log(calc(57)); // [57,50,[[50,0,399,413]]]
```
Together with the [56-move rooted construction](https://github.com/eliottcassidy2000/math/blob/4dfb071bd0539599e9b099470c950b1246417094/research/moore-57-ferrers-48-to-56-pin-bound.md), the valid conditional range is 51–56. The witness and the lower bound are about a symbolic degree-57 Ferrers guard, not evidence for the existence of the graph.
