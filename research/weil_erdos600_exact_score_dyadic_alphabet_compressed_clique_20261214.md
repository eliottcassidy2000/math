# Exact score stays W[1]-hard with a compressed, purely dyadic alphabet

For every fixed positive integer g there is a parsimonious reduction from multicolored k-Clique to the compact exact-score slice of actual cap-one lifts, with an eligible star forest and at most **ceil(k/g)+1 distinct sizes**. All physical sizes are powers of two; more precisely they are consecutive powers of one common dyadic radix B. The output size is f_g(k) N^{O(g)}, where N bounds the source order. At g=1 this improves the [3k+7-size reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) to k+1. The [Clique exponent lower bound](https://www.sciencedirect.com/science/article/pii/S0022000006000675) still rules out a sublinear exponent in the alphabet parameter under its hypothesis. Larger fixed g buys a smaller alphabet, not a uniform reduction with a k-dependent grouping factor and fixed output exponent.

## Bundle a fixed number of colors in one physical size

Start with the candidate signs and the signed linear registers in the prior reduction. Each color owns its incidence-count, first-moment and second-moment registers. Assign the three global registers (total vertex deficit, color signature and pair signature) to the first color as well. This retains the same semantics: carry-free vertex choice, variance zero at each marked endpoint, then one edge per color pair.

Partition the k colors into blocks of at most g colors. For any block list its rows as a_j·x=T_j in sequence and set L_j=1+2(Σ_i |a_ji|+|T_j|). Replace the block by one row whose coefficients and target are the sum of the original rows weighted by 1,L₁,L₁L₂,… . A packed discrepancy of zero first implies its first component is zero modulo L₁, and its magnitude is less than L₁. Divide and repeat. Thus packing is exact for the entire ternary box, not just for intended solutions. All coefficients remain nonnegative, and their magnitudes are f_g(k)N^{O(g)} since there are at most 3g+3 factors, each f(k)N^{O(1)}. These are **actual repeated leaf counts**, so this polynomial exponent matters. The [marked carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) motivates the two separate bounds: one prevents arithmetic carry, the other limits physical multiplicity. Let the resulting row count be d=ceil(k/g), and let A be the sum of its coefficients.

## Use size-one triangles for the first register

Number the rows 0,…,d−1. Use the same private-page stars as the original reduction for rows 1,…,d−1, except that a row-i leaf has size B^i, not B^i−1. Give every candidate center size B^d. To realize coefficient a_{0j}, attach a_{0j} extra private triangles at center j, **both** other vertices of each triangle having size one. The new triangles generate exactly 2a_{0j} in the original weighted degree of the center and add no eligible neighbor.

Let A be the number of ordinary movable leaves (rows 1,…,d−1 only). Let M be the candidate count and Q=M−k−binom(k,2) its forced signed total; if M is smaller than the required deficit, return a fixed NO instance using sizes one and two. Add R=A+Q isolated movable sites of size B^d. These affect balance but have no score. Choose B a power of two above 100(1+M+A+R+Σ_{i,j}a_{ij}+Σ_i|T_i|). Use the target
```
(A+2Σ_i T_i) + Σ_{i=1}^{d−1} B^i T_i + A B^d.
```
The sole highest digit forces every ordinary leaf to +1; it reads their total, which can equal A only at that corner of the ternary box. Middle digits enforce rows 1,…,d−1. In the units coefficient, each ordinary row contributes twice: once from its private-page weight in the center degree, once from the center–leaf edge products with the leaf signs fixed. Ordinary leaves contribute A. The first row contributes twice through the pairs of frozen vertices on its private triangles. After comparison with the target, the unit discrepancy is therefore exactly twice the first-row discrepancy. Each physical digit is within (-B,B) before any signs are forced, so these deductions are valid using successive reduction and division; no borrow can hide a nonzero difference.

The packed equations now hold, giving candidate total Q. Balance requires sum −R on the R isolated sites, forcing each to −1. In reverse, these auxiliary signs satisfy the score and balance for every source clique. This is a parsimonious map.

The only sizes are 1,B,…,B^d. All eligible components are stars or isolates; the extra frozen triangles do not add eligible edges or couple components. Every base edge has a unique page and no movable fiber vanishes after a unit change. The page-size cap can therefore increase by at most one. All leaves and frozen triangles are explicitly produced, so output size remains f_g(k)N^{O(g)}. The case d=1 is edgeless and occurs only when k≤g, as it must in light of the [edgeless polynomial-time case](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/research/erdos600_near_optimal_counts_and_compact_actual_lift_exact_score_hardness_20261214.md#the-compact-physical-boundary-is-degree-zero-versus-degree-one).

[Concurrent color packing](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) retains one row per color; the [isolated balance reservoir](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) avoids two extra reservoir sizes. The additional saving here uses the unit coefficient itself as the physical row, and keeps every size dyadic. A fixed g still retains the exponent obstruction; letting g grow with k raises the explicit output exponent. This is not a result about the unrestricted Erdős #600 gap.

## Replay of the packing and physical-score identity

All candidate sign vectors for all 16 two-color inputs with two vertices per color were tested for g=1 and g=2. After the top digit fixes ordinary leaves, the literal gain agrees with the source equations and each balanced solution forces a unique isolated-sign pattern.

```javascript
function check(mask,g){
 const V=4,k=2, candidates=Array.from({length:4},(_,j)=>[j]);
 for(let a=0;a<2;a++)for(let b=2;b<4;b++)if(mask>>(2*a+b-2)&1)candidates.push([a,b]);
 const M=candidates.length,N=2, rows=[], targets=[];
 const add=(f,t)=>{rows.push(candidates.map(f));targets.push(BigInt(t));};
 const power=(x,j)=>x**j;
 add(E=>E.length===1?1:0,k);
 add(E=>E.length===1?(k+1)**(E[0]>>1):0,k+2);
 for(let c=0;c<k;c++){
  add(E=>E.length===2?1:0,k-1);
  for(let j=1;j<=2;j++)add(E=>E.length===1?
    (E[0]>>1)===c?(k-1)*(power(N,j)-power(E[0]%2+1,j)):0:power(E[c]%2+1,j),(k-1)*power(N,j));
 }
 add(E=>E.length===2?1:0,1);
 const d=rows.length;
 const groups=[[0,1,2,3,4,d-1],[5,6,7]];
 const block=[];
 for(let i=0;i<k;i+=g)block.push(groups.slice(i,i+g).flat());
 const Q=BigInt(M-3), W=[], T=[];
 for(const J of block){
  const v=Array(M).fill(0n);let t=0n,P=1n;
  for(const j of J){
   const r=rows[j].map(BigInt),sum=r.reduce((a,b)=>a+b,0n);
   r.forEach((x,i)=>v[i]+=P*x);
   t+=P*(sum-targets[j]);
   P*=2n*(sum+targets[j])+1n;
  }
  W.push(v); T.push(t);
 }
 const A=W.slice(1).flat().reduce((a,b)=>a+b,0n),R=A+Q;
 const d1=BigInt(W.length);
 let B=2n;while(B<=100n*(1n+BigInt(M)+A+R+W.flat().reduce((a,b)=>a+b,0n)+T.reduce((a,b)=>a+(b<0n?-b:b),0n)))B*=2n;
 const Ts=T.reduce((a,b)=>a+b,0n);
 const target=A+2n*Ts+T.slice(1).reduce((a,v,i)=>a+v*B**BigInt(i+1),0n)+A*B**d1;
 let num=0, total=3**M;
 for(let z=0;z<total;z++){
  let y=z; const x=[];
  for(let i=0;i<M;i++){x.push(BigInt(y%3-1));y=Math.floor(y/3);}
  const expect=rows.every((r,j)=>r.reduce((s,v,i)=>s+BigInt(v)*(1n-x[i]),0n)===targets[j]);
  const S=W.map(r=>r.reduce((a,b,i)=>a+b*x[i],0n));
  const score=2n*S[0]+S.slice(1).reduce((a,v,i)=>a+v*(B**BigInt(i+1)+2n),0n)+A+A*B**d1;
  if(expect!==(score===target))throw Error("score mismatch");
  if(expect&&A+x.reduce((a,b)=>a+b,0n)!==R)throw Error("balance");
  num+=Number(expect);
 }
 if(num!==mask.toString(2).replaceAll("0","").length)throw Error("count");
}
for(let i=0;i<16;i++)for(const g of [1,2])check(i,g);
```
