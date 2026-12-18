# Two anchored quartet reads recover the split Witt loss

This extends [the weighted forest formula](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md), [Hadamard's two-state gluing](https://github.com/eliottcassidy2000/absolute-shtuka/blob/69052f76d3fd24bd752e50308636aed789ff4e5a/sources/split-witt-clade-forest-two-state-gluing.md), and [Littlewood's quartet height law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b657850e0384e5dce324e43377f07bf145c3e20b/sources/littlewood-witt-euler-quartet-height-law.md). The input is a local named configuration of g distinct points on P¹ over a discretely valued field. The output is the intrinsic split tree, with its exact lengths, and therefore both the exponential loss and the entire projected forest polynomial in the critical split-Witt estimate. This does not recover the remaining local factor exactly or give a general shtuka comparison.

## One fixed pair of anchors suffices, and its bank is sharp

Choose two named anchors a,b. In the chart taking them to 0,infinity let z_i be the nonzero affine coordinate of every other mark, defined up to common scaling. For each unordered nonanchor pair i,j keep the labeled valuations of the two ratios
```
r_ij = z_i/z_j,      1-r_ij.
```
This is one ordered quartet read: equivalently keep the three paired bracket-product valuations modulo their common minimum, preserving the name of the largest pairing if there is one. The Plücker equation gives the interpretation in any initial chart. In a DVR the minimum appears at least twice, so one winner label and one depth suffice, including the all-tied outcome.

Choose one nonanchor j0 and rescale to z_j0=1. Then v(z_i) = v(r_i,j0), and for every pair v(z_i-z_j) = v(z_j) + v(1-r_ij). This reconstructs all bracket valuations in the normalized homogeneous representatives (z_i,1), with v of the brackets to infinity equal to zero. All actual affine coordinates can be made integral by a common power of the uniformizer if desired. Thus the bank of binom(g-2,2) quartet reads suffices, simultaneously for every depth.

This count is exact within the fixed-anchor class, even adaptively on the all-tied input. At any residue size q>=g-1 choose g-2 distinct nonzero residues initially. If pair i,j is not read, make just their residues coincide but take their difference to have arbitrary positive valuation. Their coordinates are units and every other difference remains a unit. All readouts other than ij are unchanged, but an internal 2|(g−2) split of that depth appears. The same indistinguishability works for any adaptive strategy run on the all-tied input. For arbitrary, nonanchored quartet reads this argument only proves a lower bound ceil(binomial(g,2)/6) for q large enough: every pair must be included in at least one queried quartet. No unrestricted optimum is claimed.

## Recover the intrinsic splits and their actual lengths

For distinct i,j,k,l put
```
D(ij|kl) = max(0, v([ij][kl]) - max(v([ik][jl]),v([il][jk]))).
```
Changes of frame or homogeneous representatives add the same value to all three products. In an integral chart, bracket valuation is the sum of the collision increments of clades containing the pair. A clade meeting the quartet in exactly two names contributes only to the matching pairing those two. Laminarity makes all positive such contributions pick the same matching. Hence D is the length of the internal edge of the induced quartet, i.e. the distance between the disjoint tree paths i--j and k--l (zero if they meet). This is the familiar [tropical Gr(2,g) tree mechanism](https://arxiv.org/abs/math/0304218), with the length normalized as a bracket-valuation difference.

For every candidate leaf bipartition S|T with both sides at least two, take the minimum of D(ij|kl) over i,j in S and k,l in T. The minimum is the distance between the two spanning hulls (each is the union of its pair paths). It is positive exactly for an internal split. Indeed disjoint hulls are joined by a path, and an interior branch would lead to another labeled leaf in one hull, so no internal branch remains on the connecting path. Suppressing degree-two vertices makes it a single edge. This also explains why complementary rooted clades are one edge with their lengths added. The others of sizes g, g−1 or 1 carry no internal length.

The leading loss is therefore exactly sum_e gamma(h_e) length(e) in the exponent of q, where h_e is either side size and gamma(h)=[h(g−h)/(g−1)−1_(3∤h)]/3. The use of either side is valid since g is a multiple of three. Littlewood's total quartet log-height sums these same lengths with different weights; the marked read retains their individual split sizes and does not collapse the two exponents into one height.

## A second description of the forest factor, without a cyclic leaf order

Root the reconstructed tree anywhere and orient each edge away from the root. Select as eligible the internal edges with side size divisible by three. In the quotient of leaf coordinates by constants the cut indicator of a chosen edge is the vector of integrated edge increments along the root-to-leaf paths. For a set F of chosen edges, the kernel of this representation has dimension equal to the number of components of T−F **without any named leaf**. In fact the vertex potential is constant on each uncut component, and its class on the leaves vanishes exactly when the constants on the leaf-bearing components all agree. Modulo a common constant, the leafless components are precisely the free coordinates. This works over any field, including F₂.

Thus F contributes its length monomial iff every component remaining after deleting F contains a named leaf. Equivalently, identify all the leaves of T to one vertex: F is independent in the **cographic** matroid of this graph, restricted to eligible edges. The existing boundary-chord graph is a graphic representation of the same independence rule. This gives a direct tournament dictionary: the lost mixed direction is a free potential on an unobserved interior component, not a choice of orientation or a coincidence of the forest count. For a star with k eligible legs supporting triples, the unique lost top term is the deletion of all k legs, which isolates the one unmarked center.

## Exact replay

At p=11 the six points (0,121,11,1,122,12) give two 2|4 edges of length 1 and a 3|3 edge of length 2. Hence the exponent is 8/5, the forest factor is 3, and the local quartet length sum is 30. The following replay also checks the standard quartet sum against the reconstructed splits in 180 seeded banks across six primes.

```js
function splitReplay(points,p) {
const n=points.length, v=x=>{let k=0; if(!x)throw Error("duplicate");while(x%p===0){x/=p;k++}return k};
const b=(i,j)=>v(points[i]-points[j]), S=[]; let Q=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
 const a=[b(i,j)+b(k,l),b(i,k)+b(j,l),b(i,l)+b(j,k)]; Q+=Math.max(...a)-Math.min(...a);
}
for(let m=1;m<2**n;m+=2){
 const A=[],B=[];for(let i=0;i<n;i++)((m>>i)&1?A:B).push(i);
 if(Math.min(A.length,B.length)<2)continue;let len=Infinity;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=0;k<B.length;k++)for(let l=k+1;l<B.length;l++){
  const [a,a1,c,c1]=[A[i],A[j],B[k],B[l]];
  len=Math.min(len,Math.max(0,b(a,a1)+b(c,c1)-Math.max(b(a,c)+b(a1,c1),b(a,c1)+b(a1,c))));
 }
 if(len)S.push([A,B,len]);
}
const weighted=S.reduce((acc,[A,B,len])=>acc+len*A.length*(A.length-1)*B.length*(B.length-1)/4,0);
if(weighted!==Q)throw Error("quartet mismatch");return {S,Q};
}
let seed=8023;
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
for(const p of [2,3,5,7,11,13]) for(let k=0;k<30;k++){
 const s=new Set; while(s.size<6)s.add(rnd()%9007);
 splitReplay([...s],p);
}
const trial=splitReplay([0,121,11,1,122,12],11);
if(trial.Q!==30 || trial.S.map(x=>x[2]).join()!=="1,2,1") throw Error("bad example");
```

The reconstruction reads projective collision data only. It cannot see unit cross-ratio residues beyond these valuations or certify an integral global comparison.
