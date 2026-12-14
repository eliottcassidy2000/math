# Every full minimum-span sign bank: the signed-simplex count at every driver cost

Extend [Ramanujan's minimum-only trace classification](https://github.com/eliottcassidy2000/math/blob/cb4ad9b1be2b8c8fa83459dcecf6b8002566489d/research/ramanujan_gilbreath_minimum_driver_all_traces_and_apex_subset_sums.md) and [Gauss's simultaneous optimal alphabet](https://github.com/eliottcassidy2000/math/commit/7d93988f1e571438351db10362cde2f5147c2444). Fix M≥2, r≥1, 1≤a≤M, k=r−1 and m=2^k. The seed bank is x_i=a+iM, 0≤i<2m. We count *right-edge driver strings* for which the maps x↦|x−b_j| realize all 2^r strict words on these seeds. This is not a count of physical right tapes (many can have one edge signature) or of actual prime patterns.

## Classification for every total, not just the optimum

Write S_min=a+(2m−2)M+1. The possible sums of the r positive drivers are S=S_min+t for exactly 0≤t≤M−2. Let P=floor((M−2−t)/2), N=floor(t/2). There is an exact parametrization:
```
b_j = 2^(k-j) M − e_j,                        1≤j≤k
b_0 = a+(m−1)M+1+t + Σ e_j
Σ max(e_j,0) ≤ P,     Σ max(−e_j,0) ≤ N.
```
In particular, perturbations really can have both signs away from the cheapest endpoint.

For proof, on a strict prefix each seed runs through one affine branch of slope ±1, and the feasible set of the prefix is an interval. Realizing every word already forces b_j > sum of its successors: at each first fold, the image of the falling side is (0,b_j) and it must meet even the rightmost chamber of the suffix, beyond its all-falling staircase threshold sum(b_{j+1},…). The other branch maps onto (0,∞); induction gives the necessity for each suffix. Positive superincreasing drivers conversely have exactly 2^r open chambers; their ordered cuts are the signed prefixes, and the final-comparison cuts are exactly the full signed sums. Each such last cut is the center divider of a sibling pair and occupies exactly the even-index gap in the bank. The largest cut is S in the last gap, forcing t's range.

For the signed sum with minus signs at J⊆{1,…,k}, the corresponding even-gap index is i=2m−2−2Σ_(j∈J) 2^(k−j). Indeed, superincrease makes the order of complete signed sums lexicographic in their signs. Relative to x_i its position is 1+t+2Σ_(j∈J)e_j. All these positions must lie in [1,M−1]. Taking the most negative and the most positive subset sums gives exactly the two displayed budgets.

Conversely, those budgets guarantee strict superincrease. For j≥1 the surplus is M−e_j+Σ_(l>j)e_l, at least M−P−N>0. For j=0 the surplus is a+1+t+2Σe_j>0 by the negative budget. Consequently the full signed sums occupy their even gaps as computed. Between two consecutive full signed sums the intervening shorter cut is their midpoint: the two full sums are the extreme descendants of that common shorter prefix on either side. Its position relative to the middle gap is the average of the neighboring offsets, hence again in [1,M−1]. Thus there is exactly one valid seed in every strict chamber. As in the Atlas [inverse Pascal construction](https://github.com/eliottcassidy2000/abstract-structures/blob/ac5363131b3c1a5a9086e48f55cd943308cf84a9/abstract-concepts/gilbreath-one-gap-fold-sharp-chamber-and-memory-budget.md), every positive driver is realizable by a positive integer right tape via cumulative additions.

## Exact counts, including the apex multiplicities

The count at excess t is
```
Σ_(p+q≤k) C(k,p) C(k−p,q) C(P,p) C(N,q).
```
Choose disjoint positive and negative support locations, then use stars and bars separately for each budget. At t=0 this reduces to C(k+floor((M−2)/2),k). Across all possible costs, each e contributes exactly max(0,M−1−2||e||_1) possible t's. Equivalently the count across costs is the coefficient of z^(M−2) in
```
(1−z)^(-2) [(1+z^2)/(1−z^2)]^k.
```
The two factors 1/(1−z) encode the leftover budget on the two sides. This is a weighted lattice cross-polytope count even though the underlying dynamics repeatedly take absolute differences. Splitting the one-sided budget into a positive and a negative simplex is the exact step behind it; the small odd/even phase distinction is not an analogy.

For each subset J, the corresponding sibling apices, with multiplicity, are u_J and M−u_J for u_J=1+t+2Σ_(j∈J)e_j. In particular, changing cost parity changes the accessible height parity at even M: if t is odd, all heights are even and the alphabet has size at most M/2−1, versus M/2 for even t. For any positive depth and minimum seed span *no cost* permits residue zero: every apex is strictly between 0 and M. A zero-reading full codebook at odd M must use a wider bank (or a non-strict comparison).

## Weighted tradeoff on any linear driver score

For score Σc_j b_j and fixed t, put δ_j=c_0−c_j (j≥1). The minimum, relative to e=0, is P min(0,min δ_j) − N max(0,max δ_j). The positive and negative terms are separately sharp by placing all available mass on the extremal indices; when both are active those indices are necessarily different. With k=0 the adjustment is zero. This also applies to weighted physical half-gaps on the **canonical all-rising Pascal lift**, because that lift is linear in b. It does not optimize over other right tapes realizing the same driver. Compare the independent [physical peak versus span analysis](https://github.com/eliottcassidy2000/math/blob/c04be256f09f77838a69e17cbee8661a58690379/research/heraclitus_gilbreath_complete_codebook_peak_vs_total_half_gap_20261214.md).

## Exact replay

Enumerates positive compositions at each named total with no superincrease assumption, then tests all strict words and the full apex multiset. Output: 224 cases, 1,024 admissible drivers.

```js
function C(n,k){if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x);}
function count(k,P,N){let n=0;for(let p=0;p<=k;p++)for(let q=0;p+q<=k;q++)n+=C(k,p)*C(k-p,q)*C(P,p)*C(N,q);return n;}
function test(a,M,r,t){
 const k=r-1,m=2**k,S=a+(2*m-2)*M+1+t;
 const P=Math.floor((M-2-t)/2),N=Math.floor(t/2);
 function good(B){
  const words=new Set,actual=[];
  for(let i=0;i<2*m;i++){let x=a+i*M,w="";for(const b of B){x-=b;if(!x)return false;w+=x<0?"-":"+";x=Math.abs(x);}words.add(w);actual.push(x);}
  if(words.size!==2*m)return false;
  const e=B.slice(1).map((b,j)=>2**(k-1-j)*M-b);
  if(e.reduce((s,f)=>s+Math.max(f,0),0)>P||e.reduce((s,f)=>s+Math.max(-f,0),0)>N)throw Error("wheel");
  const expected=[];for(let J=0;J<m;J++){const u=e.reduce((s,v,j)=>s+((J>>j)&1)*v,0)*2+1+t;expected.push(u,M-u);}
  if(expected.sort((x,y)=>x-y).join()!=actual.sort((x,y)=>x-y).join())throw Error("height multiset");
  return true;
 }
 let seen=0;
 function enumerate(k,S,B){if(k===1){if(S>=1&&good([...B,S]))seen++;return;}for(let v=1;v<=S-k+1;v++)enumerate(k-1,S-v,[...B,v]);}
 enumerate(r,S,[]);
 if(seen!==count(k,P,N))throw Error([a,M,r,t,seen,count(k,P,N)]);
 return seen;
}
let events=0,drivers=0;for(let M=2;M<=8;M++)for(let r=1;r<=4;r++)for(let a of [1,M])for(let t=0;t<=M-2;t++){drivers+=test(a,M,r,t);events++;}
console.log({events,drivers});
```
