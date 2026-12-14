# A meet-closed Pascal read cannot insure 35 paid cells with 37 lanes

The [odd-bucket saturation criterion](https://github.com/eliottcassidy2000/math/blob/b634b12e02b0438db7654c6d183da05d4f00a193/research/gilbreath_pascal_lane_optimum_meet_closure_exact_weight_spectrum_20261214.md) and [erasure inverse-column formula](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) identify a 35-lane witness, but its robustness is different. **No intersection-closed set of 37 lanes on the nine-bit cube, with any transcript, guarantees 35 paid outputs after one erasure.** In fact, a nonsaturated meet-closed set giving at least k−2 after every one of its k reads can be erased has at most six lanes. The only larger possibility for this small a loss is a chain with every bucket odd; it has at most n+1 lanes on an n-bit cube.

This is a structural exclusion of the entire meet-closed design family, not an exclusion of all 37-lane designs. The [56-lane construction](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) and the 37-lane universal lower bound concern the unrestricted family.

## The inverse-column test

Let Z be the set of even buckets in the full transcript, z=|Z|. A meet-closed read has disjoint bucket equations, so the full minimum is k−z. Erasing r permits either original parity word or its XOR with the Möbius column C_r=mu_R e_r. Therefore the loss-at-most-two condition is exactly z<=2 together with

    z + |C_r| − 2 |C_r intersect Z| <= 2          for every r.

A column contains its own index and all immediate upper covers. Its support can only go upward; on a chain interval its inverse coefficient is zero beyond an immediate successor. These facts follow from the recursive zeta inverse.

We repeatedly use a simple finite-poset fact: a meet-closed family in which each element has at most one immediate upper cover is a chain. Otherwise the meet of an incomparable pair has two distinct ancestors, whereas successive covers from that meet never branch.

## No even buckets

Each column has size at most two, so there is at most one immediate upper cover and R is a chain. Conversely a chain has just its diagonal and successor in each column, so all chains qualify.

## One even bucket a

Any lane not below a has no intersection with Z in its column and is therefore maximal (its column size is at most one). Within the strict downset below a, each column has at most two nonzero **odd** entries including itself, hence at most one immediate cover within that downset. This downset is meet-closed and convex in the poset, so it is a chain. It actually has at most one element: if a chain member has a successor still strictly below a, its coefficient at a vanishes, but its own index and this successor already give two entries, contrary to the test for z=1 and no intersection with Z.

If the downset is empty, meet closure makes a the minimum and all other elements cover it; |C_a|<=3 gives at most three lanes. Otherwise write b for its one element and split the maxima other than a into p that are above a, and q that meet a at b. The a-column has 1+p entries, so p<=2. The b-column has b,a and the q direct covers in the other group (the contribution at any of the p upper maxima cancels along b<a<max), hence q<=1. Thus k<=5.

## Two even buckets

Every maximal element must be even (otherwise its single-entry column adds a third even bucket). If both even elements are maximal, the odd family is meet-closed, and each odd element has at most one odd upper cover by the column test. It is a chain. Any member with an odd successor lies below at least one maximal through a chain interval of length at least two, and thus touches at most one even bucket in its column. Its own entry and the odd successor then give too many entries. The odd chain has at most one member, giving k<=3.

Otherwise let a be the nonmaximal even bucket and T the unique maximal (also even). The strict downset below a is again a chain, with at most one element. For if it has a successor of an odd member still strictly below a, the column at that member has a zero entry at a and at least two odd entries, violating the test for at most one even contact. Every element outside the downset including a, except T itself, has a column containing only itself and T: it cannot touch a, so it needs to touch T and have column size at most two. These elements are incomparable and cover the downset according to their meet with a.

If nothing lies strictly below a, then a is a minimum, all those p elements cover a, and the a-column consists of a, the p covers and possibly T with parity 1+p. The column test gives p<=2. If the one element b lies below a, split the outside elements into p above a and q meeting a at b. The a-column has a, the p covers, and T with parity 1+p; hence p<=2. The b-column has b,a and the q outside covers, and has T with parity q; hence q<=1. This gives **k<=6**. Equality is attained on four bits by masks (0,1,3,5,8,15), with even buckets 1 and 15; embedding into a higher-dimensional cube preserves it.

The argument concerns only the free-input Pascal witness. It gives the concrete design restriction that any 37-lane solution for the prime 84,047 chart must **fail meet closure even before erasure**. It neither finds such a layout nor controls an actual prime wall.

Atlas draws: [marked-lattice precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) retains the inverse columns, not just their rank; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) separates losing a coordinate from requiring every singleton loss to be safe; [fixed fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) keep the classification by even buckets, not by raw observation bits.

## Replay

```js
function brute(bits){
 const n=1<<bits,pos=Array.from({length:n},(_,i)=>i),ret=[0,0,0],sample=[];
 function wt(m){let s=0;for(;m;m&=m-1)s++;return s;}
 for(let mask=1;mask<1<<n;mask++){
   const Q=pos.filter(x=>mask>>x&1),k=Q.length;
   if(Q.some(x=>Q.some(y=>!(mask>>(x&y)&1))))continue;
   const M=Q.map((r,i)=>Q.reduce((b,t,j)=>b|((i!==j&&(t&r)===t)?1<<j:0),0));
   const inv=Q.map((_,i)=>{let m=0;
     for(let j=0;j<k;j++)if((+(i===j)+wt(M[j]&m))&1)m|=1<<j;
     return m;
   });
   const Z=[0,...Q.map((_,i)=>1<<i)];
   for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)Z.push((1<<i)|(1<<j));
   for(const z of Z)if(inv.every(c=>wt(c^z)<=2)){
     const d=wt(z);if(k>ret[d]){ret[d]=k;sample[d]={Q,z};}
   }
 }
 return [ret,sample];
}
if(brute(3)[0].join()!=="4,4,5"||brute(4)[0].join()!=="5,5,6")throw Error("small classification");
```
