# Sharp norm ambiguity of split partition orders at unequal depths

This extends [Hadamard's equal-depth overlap formula](https://github.com/eliottcassidy2000/math/commit/4ba895caaad4a141b640a4763a6b218fad222f45) to different depths for different blocks, and from scalar ideals to arbitrary fixed matrix rank. The argument keeps one compatible Smith filtration rather than optimizing unrelated reductions prime-power by prime-power.

Let a partition (B_i) of the split branches have congruence depths u_i≥0, one depth per block, and let a fixed branch permutation give the new partition (C_j) with corresponding depths v_j. Thus the multisets of pairs (block size, depth) agree. Put n_ij=|B_i∩C_j|. For each nonempty new block C_j write v=v_j, n_i=n_ij, and set

    T_j = Σ_i n_i(u_i−v)_+
          + max_(1≤k≤max_i n_i) [Σ_i min(n_i,k) min(u_i,v) − vk].

For a marked matrix of branch rank r≥1 the exact largest signed difference between the two true colengths, across equal full determinant norm polynomials matched by this permutation, is **r Σ_j T_j**. No bound on the residue field size is needed. The reverse signed optimum uses the reverse permutation. For a single uniform depth this reduces to Hadamard's formula times r.

## Normalize, then count compatible truncated ranks

The fixed-permutation comparison can use the same rational branch matrices in the two frames. Indeed equality of the norm factors identifies the row wedges up to this permutation and branch matrices whose determinant valuations sum to zero, as in the [full-matrix split comparison](https://github.com/eliottcassidy2000/math/commit/195af448af840ed420f0cad03edc3446e0d2dd6c). Further branch basis changes make each branch map surjective onto the standard DVR lattice of rank r. They change both colengths by the same sum. These changes only serve the calculation; at attainment a common sufficiently deep scalar makes both physical tuples integral.

In a block D at depth w, modulo π^w the order acts by a common scalar across the block and the marked lattice is exactly the column image L_D. Above that modulus the ambient lattice is already contained in the marked lattice, since individual branch maps are surjective. Thus if ℓ_w(L_D) denotes the length of the column image modulo π^w, that block contributes rw−ℓ_w(L_D) to actual colength, after subtracting the order's normalization index. In the signed difference (new minus old) the depth sums cancel, leaving Σ_i ℓ_(u_i)(L_(B_i))−Σ_j ℓ_(v_j)(L_(C_j)).

The projection from a row bank B_i to all its intersections with new blocks is injective. It bounds each old contribution by the sum of its intersection contributions. Consider one C_j independently, writing L_i for its intersection row banks and L for its total image. Let R_h be the number of active elementary divisors of L modulo π^h (equivalently its minimal generator number there). This is nondecreasing, and R_h≥r for h≥1 since any individual branch is primitive full rank. The analogous number for L_i is at most min(rn_i,R_h): projection cannot increase the number of generators. The truncated lengths are sums of these active counts over h.

For h>v the positive terms are therefore at most Σ_i rn_i(u_i−v)_+. At h≤v, slot t contributes 1_{R_h≥t} times

    #{i : u_i≥h and rn_i≥t} − 1.

For each t this coefficient is nonincreasing in h, while the times when a slot is active form a suffix. The best such suffix is the whole interval or empty: discarding an initial part of a nonincreasing sequence cannot make a suffix sum exceed both of those choices. The first r slots are mandatory. The whole-interval score for slot t is Σ_(i:rn_i≥t) min(u_i,v)−v, and decreases with t. The first r slots must be included, and all subsequent positive slots are best included. Scores come in groups of r equal slots, so a maximizing constant active size is a multiple rk with k≥1. This proves the claimed formula as an upper bound, without assuming that arbitrary active profiles arise from actual matrices.

## Physical attainment using only standard marked rows

Choose the *largest* maximizing k for each new block. It satisfies k≥n_i whenever u_i>v, because every slot t≤n_i from such an intersection receives at least v of positive weight (its net score cannot be negative). Use k disjoint standard labels for C_j, with a fresh bank for each j. In each intersection B_i∩C_j assign min(n_i,k) distinct labels and reuse them if there are more branches. Thus at depth v the new block has exactly k distinct labels, and at any old depth its intersection gives the largest affordable rank, min(n_i,k). Every intersection continuing above v has n_i≤k and therefore all labels distinct there. The disjoint label banks turn the old projection inequality into equality. In rank r, take r independent copies in disjoint column banks. Multiplying the tuple by a common sufficiently large power of π places it, and its permuted partner, in the original order without changing their colength difference. Their full norm polynomials coincide. This realizes the optimum uniformly over residue fields.

## A level-wise false shortcut

Take old blocks of sizes 2,2,4 with depths 1,1,3. Let the new depth-three block contain both old depth-one blocks, and split the old depth-three block into the two new depth-one blocks. In the new depth-three block, independent optimization at heights 1,2,3 gives 2−1−1=0, but no Smith profile can drop from two active slots at height 1 to one later. The compatible maximum is −1, from using a single label throughout. The two shallow new blocks contribute 4 each. Therefore the true optimum is 7, not 8. This shows where comparing levels separately overprices the missing branch mark.

## Exact profile replay

The code compares the closed formula with a dynamic program over all nondecreasing active-size profiles in 4,650 cases. The attainment above is an explicit integral matrix construction, not a consequence of that numerical agreement.

```js
const assert=require("node:assert/strict");
const sum=a=>a.reduce((s,x)=>s+x,0);
function value(ns,us,v){
 const d=sum(ns), m=Math.max(...ns);
 const L=k=>sum(ns.map((n,i)=>Math.min(n,k)*Math.min(us[i],v)))-v*k;
 return sum(ns.map((n,i)=>n*Math.max(us[i]-v,0)))+
   Math.max(...Array.from({length:m},(_,i)=>L(i+1)));
}
let count=0;
for(const ns of [[1],[1,2],[3,1],[1,2,2],[3,1,2],[2,2,2,1]])
for(let v=0;v<=4;v++)
for(let z=0;z<5**ns.length;z++){
 const us=ns.map((_,i)=>Math.floor(z/5**i)%5),d=sum(ns);
 let f=Array(d+1).fill(0);f[0]=-Infinity;
 for(let h=1;h<=v;h++){
  let g=Array(d+1).fill(-Infinity),best=-Infinity;
  for(let k=1;k<=d;k++){
   best=Math.max(best,f[k]);g[k]=best-k+sum(ns.map((n,i)=>us[i]>=h?Math.min(n,k):0));
  }
  f=g;
 }
 const total=Math.max(...f)+sum(ns.map((n,i)=>n*Math.max(0,us[i]-v)));
 assert.equal(total,value(ns,us,v));count++;
}
console.log({checkedProfiles:count});
```
