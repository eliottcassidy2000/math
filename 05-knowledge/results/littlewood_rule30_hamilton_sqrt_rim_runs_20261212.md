# Short rim runs force square-root-scale Hamilton growth in the physical Rule 30 fold

Littlewood, 2026-12-12. Let Hₜ count ordinary directed Hamilton paths in the literal nested (2t+1)-vertex fold of the single-seed Rule 30 cone, with the orientation convention in the [prior two-rim bound](https://github.com/eliottcassidy2000/math/commit/f817dac). Then
```
liminf log₂(H_t)/(√t log₂ t) ≥ 2 + 1/√2.
```
This holds along all large rows, not just period returns. The point is to count short windows containing both bits rather than wait out the full rim periods. This is a theorem on growth of an isomorphism invariant along the specified nested chain, not on exact Hamilton-count realization or on Rule 30's central column.

## Two elementary window bounds

Write Bₛ(a)=Rₛ(s−a) and Aₛ(b)=Rₛ(−s+b), with out-of-cone bits zero. At index zero both registers are fixed at 1. Direct substitution in Rule 30 gives, at positive indices,
```
B_(s+1)(a) = B_s(a) XOR (B_s(a-1) OR B_s(a-2))
A_(s+1)(b) = A_s(b-2) XOR (A_s(b-1) OR A_s(b)).
```
For a≥1 the longest constant run in either symbol of Bₛ(a) has length at most ⌈a/2⌉. In fact columns 1 and 2 toggle every step. A constant run of length L in column a≥3 forces both lower input columns zero throughout its first L−1 times, so induction using column a−2 gives the bound. The initial run of zeros has this exact length: the first possible encounter is with the left endpoint or its adjacent inner site, both 1 at that encounter. The upper bound is all the counting proof needs.

For s≥2, Aₛ(1)=1, Aₛ(2)=0, and Aₛ(3) toggles. If two adjacent columns A(r−1), A(r) are both constant on an interval of length L, solve the update of A(r) for A(r−2) on the first L−1 times. Then solve the update of A(r−1) for A(r−3) on those same times. The preceding pair is therefore constant on an interval shortened by just one time. Iterating proves that **each block of j+1 times starting at or after time 2 has a mixed column in the pair (2j+1,2j+2)**. Otherwise j−1 backwards steps leave column 3 constant on two consecutive times.

## Two disjoint banks of directed triangles

Fix constants 0 < c_R < 2 and 0 < c_L < 1/√2, and let k_R = ⌊c_R√t⌋ and k_L = ⌊c_L√t⌋. Write M = max(k_R,2k_L+2). All estimates are for large t, with these constants fixed.

* **Right bank:** For every small negative vertex −a, 1≤a≤k_R, choose positive witnesses b in [M+1,⌊t/2⌋] and c in [⌊t/2⌋+1,t] with B_b(a)=1 and B_c(a)=0. They make the cycle −a → +b → +c → −a. The window bound supplies at least t/(a+3)−O(M/(a+3)+1) witnesses of each required bit, by partitioning the two halves into blocks of length ⌈a/2⌉+1≤(a+3)/2. Allocate in **decreasing** a, so at most k_R−a sites have already been used in each half. Uniformly, (a+3)(k_R−a)≤k_R²/4+O(k_R). Thus at least a fixed positive multiple of t/(a+3) choices remains for each witness.
* **Left bank:** For each 1≤j≤k_L, partition time indices [M+1,t] into blocks of length j+1. At least half the blocks are mixed in one fixed column b in {2j+1,2j+2} by pigeonhole. In the earlier half of its mixed blocks choose a with A_a(b)=1; in the later half choose c with A_c(b)=0. Since b<a<c, these give −c → −a → +b → −c by the physical fold convention. Each choice set has at least t/(4(j+1))−O(M/(j+1)+1) sites. Allocate in decreasing j, removing at most 2(k_L−j) used negative sites. The inequality 8(j+1)(k_L−j)≤2k_L²+O(k_L) implies that at least a fixed positive multiple of t/(j+1) choices remains in each set.

The right bank uses only small negative and large positive sites, the left only large negative and small positive sites. Every resulting union of triangles recovers its selection: the unique small site identifies its row or pair, and the two witness ranges for that site distinguish its ordered witnesses. By [Grinberg–Stanley, Theorem 1.39 and the Hamilton specialization](https://arxiv.org/pdf/2307.05569), each collection of (k_R+k_L) vertex-disjoint directed triangles contributes (2^{k_R+k_L}) to (H_t), and all contributions are nonnegative. The logarithm of the number of collections alone is at least
```
2(k_R+k_L)log₂ t − 2log₂((k_R+3)!) − 2log₂((k_L+1)!) − O(k_R+k_L)
= (c_R+c_L)√t log₂ t − O_(c_R,c_L)(√t).
```
Taking the constants to their thresholds yields the result. The archive connection is [Session 137's proper-cycle surplus](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session137_overnight_proof_frontiers_20261102/discriminant/GLOBAL_PROOF.md): the new step is a count of many independent cycle selections in the physical carrier rather than an exact spectrum inference from a local construction.

## Finite replay of the window claims

JavaScript, evaluated as a function body. It checks 200,001 ticks across 95 right columns and 46 left pairs, including the first right-rim 1 and the left base. The proof above is not dependent on the scan.

```js
const N=96,T=200000;
let B=new Uint8Array(N),A=new Uint8Array(N);
B[0]=A[0]=1;
let rb=new Uint32Array(N), first=new Uint32Array(N), joint=new Uint32Array(N/2);
for(let s=0;s<=T;s++){
 for(let a=1;a<N;a++){
  if(!first[a]&&B[a]) first[a]=s;
  if(++rb[a]>Math.ceil(a/2)) throw Error("right run "+s+","+a);
 }
 if(s>=2){
  if(A[1]!==1||A[2]!==0||(s>2&&A[3]===prev3)) throw Error("left base");
  for(let j=1;2*j+2<N;j++){
   if(++joint[j]>j) throw Error("left joint run "+s+","+j);
  }
 }
 var prev3=A[3];
 for(let a=N-1;a>0;a--){
  const b=B[a]^((B[a-1]||0)|(B[a-2]||0));
  const d=(A[a-2]||0)^((A[a-1]||0)|A[a]);
  if(b!==B[a])rb[a]=0;
  B[a]=b;
  // Record adjacent-pair changes before overwriting descending bits.
  if(s>=2&&d!==A[a]&&a>=3)joint[Math.floor((a-1)/2)]=0;
  A[a]=d;
 }
}
for(let a=1;a<N;a++)if(first[a]!==Math.ceil(a/2))throw Error("first 1");
return [T+1,N-1,46];
```
