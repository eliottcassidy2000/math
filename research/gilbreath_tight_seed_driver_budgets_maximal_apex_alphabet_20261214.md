# The tight seed and driver budgets still allow a maximal apex alphabet

Join [Neményi's smallest full seed bank](https://github.com/eliottcassidy2000/math/blob/46ad88fc1b9495093fd86e2fc8345f904b7dd42f/research/gilbreath_fixed_tail_complete_sign_codebook_minimum_seed_span_20261214.md), [Ramanujan's sharp Gray driver budget](https://github.com/eliottcassidy2000/math/blob/bda338e4ed6755e4df8da24f088103a999d24e19/research/ramanujan_gilbreath_one_gap_gray_path_sharp_driver_budget.md), and [the unconstrained modular support theorem](https://github.com/eliottcassidy2000/math/blob/6ca599bfbd09513a6ccab4359424f6c640009d2d/research/gilbreath_common_right_driver_full_sign_memory_20261214.md).

For M≥2, r≥1 and least positive representative a, use the **smallest** seed bank x_i=a+iM, 0≤i<2^r, and require all 2^r strict sign words. Then the sharp number of distinct final heights (also distinct residues) is
```
min(2^r, M−1)   for odd M,
min(2^r, M/2)   for even M.
```
This maximum can be attained **at the same time** as the **minimum** total driver a+(2^r−2)M+1. Thus forcing the cheapest seed bank and cheapest driver loses only the zero residue for odd M; it does not cost a further bit of terminal information. This is an unconditional integer-tape result, not an assertion of consecutive primes at every depth.

## Upper bound: the final comparisons come in sibling pairs
Each strict prefix has one interval of seeds; after its last comparison it has two child intervals. Because every word is represented and there are exactly 2^r seeds total, the two seeds for each prefix are consecutive, x_(2i) and x_(2i+1). The preceding edge-value map is affine with slope ±1 on their whole prefix interval, so its last zero is an integer strictly between these seeds. Their apices are the positive distances to that zero, hence sum to M and both lie in [1,M−1]. For even M there is also a single fixed parity for every output, with at most M/2 members in that interval. The all-fall threshold is the sum of the drivers and is the final cut, so that sum must be at least x_(2^r−2)+1. Likewise 2^r distinct positive seeds in a residue class require largest seed at least x_(2^r−1).

## Simultaneous construction
Put m=2^(r−1). For odd M let D=min(m,(M−1)/2); for even M let D=min(m,floor((M+2)/4)). Choose r−1 nonnegative increments e_j with sum D−1 and with every subset sum in [0,D−1] present. Starting with sum s=0, choose e_j=min(s+1,D−1−s) successively; each step joins adjacent intervals and D≤2^(r−1) guarantees completion. Set
```
b_0 = a+(m−1)M+D,
b_j = 2^(r−1−j) M−e_j   (1≤j<r).
```
All these drivers are positive and each exceeds the sum of the later drivers: for j≥1 the ideal dyadic difference is M and the subtracted error is at most D−1<M; for j=0 the difference is positive directly. The full set of cuts consists of b_0 and the successive signed sums b_0±b_1±…±b_j for 1≤j<r. This follows by pulling each zero back through the earlier absolute values; strict superincrease ensures every branch of the backward construction stays positive.

With e=0 and D=0, the base cuts are a+iM for i=0,…,2m−2, each once: the signed binary sums of successive leading powers fill distinct dyadic strata, and the full-length sums are the even i. The perturbation D−sum(±e_j) lies in [1,2D−1] inside each gap, since 2D−1<M. So exactly one cut lies strictly between each successive pair of seeds. On the even gaps (last sibling boundaries) these perturbations range over every odd value 1,3,…,2D−1. Their reflected complements M−t give the other heights. For odd M the sets have opposite parity and are disjoint. For even M they are disjoint until the midpoint is included (the case M=2 mod 4 at saturation), when they share exactly that midpoint. This gives exactly the upper-bound count.

The driver sum is a+(2m−2)M+D−(D−1), exactly the minimum. As usual the positive driver is realized by g_i=sum_(j≤i)binom(i,j)b_j, whose forward differences are positive. Taking the perturbations with a **minus** sign is what preserves the minimum last cutoff while spreading all the intermediate sibling gaps.

## Exact replay
```js
let checks=0;
for(let r=1;r<=10;r++)for(let M=2;M<=100;M++)for(const a of [...new Set([1,Math.floor(M/2),M])]){
 const m=1<<(r-1), D=Math.min(m,M%2?(M-1)/2:Math.floor((M+2)/4));
 let S=0;const b=[a+(m-1)*M+D];
 for(let j=1;j<r;j++){
   const e=Math.min(S+1,D-1-S);S+=e;
   b.push((1<<(r-1-j))*M-e);
 }
 if(b.reduce((s,x)=>s+x,0)!==a+(2*m-2)*M+1)throw Error('driver cost');
 if(S!==D-1)throw Error([r,M,a]);
 const w=new Set(),v=new Set();
 for(let i=0;i<2*m;i++){
   let x=a+i*M,s="";
   for(const y of b){x-=y;if(!x)throw Error('not strict');s+=x>0?'+':'-';x=Math.abs(x);}
   w.add(s);v.add(x);
 }
 if(w.size!==2*m||v.size!==Math.min(2*m,M%2?M-1:M/2)||[...v].some(x=>x>=M))throw Error([r,M,a,b,v.size]);
 checks++;
}
console.log(checks);
```
