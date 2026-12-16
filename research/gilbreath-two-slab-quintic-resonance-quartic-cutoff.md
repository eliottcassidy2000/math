# Fifth-order two-slab resonance lasts to quartic separation

Take two length-L slabs with starts 0 and D. Let the grade-five diameter be the largest fifth binomial-moment difference between two distinct-slot selections with equal per-slab quotas and equal joint moments through grade four. For even L, the following sharp orders hold (constants absolute, L sufficiently large):
  
- **CL ≤ D ≤ cL⁴:** grade-five diameter **Θ(D²L⁴)**.
- **D ≥ CL⁴:** grade-five diameter **Θ(DL⁵)**.

Both lower bounds use half-full slabs. They compare two subsets in the same lower-moment fiber; they do not assert that the common lower moments equal the fractional center, or that the fifth values fill an interval. This is the grade-five companion to the [quartic L³ cutoff](https://github.com/eliottcassidy2000/math/blob/7509a43dcec06066f8bdd04c322fdaa30fab435b/research/gilbreath-two-slab-quartic-resonance-integral-cutoff.md).

## Exact algebra: the transferred moment is quadratic

Center at (D+L−1)/2, and put d=(D−L+1)/2. The right-hand coordinates are d+j, j=0,…,L−1. Antisymmetrize the signed difference of the two selections under reflection across the center. This does not change any odd centered moment. On the right, the resulting coefficients are half-integers in [−1,1] with sum zero. Denote their local power sums by b_k. The two odd constraints are
  
```
b₁=0,  b₃=−3d b₂.
```
  
All even centered moments have vanished under antisymmetrization. The fifth centered power-sum difference is
```
−40d³ b₂ + 10d b₄ + 2b₅.
```
Translation back to ordinary coordinates preserves the degree-five difference since the lower differences vanish. The binomial-moment difference is the displayed power difference divided by 120.

Always |b_k|=O(L^(k+1)). Therefore |b₂|=O(L⁴/D), and the fifth difference is O(D²L⁴+DL⁵+L⁶). But b₂ is a half-integer, so at D≥CL⁴ it must vanish. Then b₃ vanishes as well, and the bound is O(DL⁵). This applies to general selections, not just reflected ones.

## Matching distinct-slot constructions

A fixed grade-k primitive signed stencil exists for k=2,3. For grade two combine a translated product with steps (1,3) and the negative product with steps (1,2); their leading binomial coefficients are 3 and 2. For grade three use two products with steps (1,2,4) minus one with steps (1,3,5), paying 8+8−15. Take the translates disjoint. Every stencil has equal positive and negative mass, distinct support, and zero binomial moments of degrees below k.

In an interval of length H such a stencil realizes *every* grade-k integer of magnitude ≤c_k H^(k+1), with disjoint sites. To see this, take the top dilation a power of two comparable to H but with stencil footprint ≤H/2. Its coefficient is a^k. The lower dilations supply the base-2^k digits with at most 2^k−1 copies at each of O(log H) scales. A coefficient of magnitude ≤c_k H^(k+1) needs only O(c_k H) top copies. For each copy there are at least H/2 translates, and each occupied site forbids at most a fixed stencil-size number of them. Greedy disjoint placement therefore works for sufficiently small c_k. Orient all copies according to the sign of the target.

For the resonant construction, choose a grade-two correction B₂ (binomial basis) of even magnitude Θ(L⁴/D) in a small fixed fraction εL of the right slab; then b₂=2B₂ and b₁=0. Its own B₃ is O(ε⁴L⁴) by the size of its interval, placed at local origin. In the disjoint remainder use a grade-three stencil bank to set the total B₃ to −(d+1)B₂. The latter is integral and O(cL⁴), so ε and c sufficiently small make the repair fit. Pascal's power/binomial conversion gives b₃=−3d b₂. Reflect this right-hand correction antisymmetrically into the left slab. The leading term has size Θ(D²L⁴), dominating O(DL⁵+L⁶) when D≥CL. Each slab can be filled to half quota by adding the same untouched slots to both selections; the positive and negative supports are disjoint.

For the far range, instead pack Ω(L) disjoint translates of a single degree-four Prouhet stencil, dilated by a factor comparable to L and oriented alike. The leading b₄ is Θ(L⁵) and b₀,…,b₃ vanish. The same reflection now gives Θ(DL⁵).

For example, with L=8, D=17 use right selections {1,2,3,7} and {0,2,5,6}, and reflect the opposite selections onto the left. The common lower fiber has a fifth binomial difference of **420**. This is neither a center-specific result nor a prime-gap realization.

```js
const p=(n,k)=>BigInt(n)**BigInt(k);
function ch(n,k){let c=1n;n=BigInt(n);for(let i=1;i<=k;i++)c=c*(n+1n-BigInt(i))/BigInt(i);return c;}
const fixtures=[
 [8,17,[0,2,5,6],[1,2,3,7],420n],
 [10,31,[0,2,3,6,8],[1,2,3,4,9],2520n],
 [12,73,[0,1,4,6,8,9],[1,2,3,5,6,11],32550n],
 [16,126,[0,1,2,3,9,11,12,13],[1,2,3,4,5,7,14,15],336840n]
];
for(const [L,D,U,V,t] of fixtures){
 const A=[...V.map(j=>D+j),...U.map(j=>L-1-j)],B=[...U.map(j=>D+j),...V.map(j=>L-1-j)];
 const jet=Array.from({length:6},(_,k)=>A.reduce((s,j)=>s+ch(j,k),0n)-B.reduce((s,j)=>s+ch(j,k),0n));
 if(jet.slice(0,5).some(Boolean)||jet[5]!==t||new Set(A).size!==L||new Set(B).size!==L)throw Error("fixture");
 const b=Array.from({length:6},(_,k)=>V.reduce((s,j)=>s+p(j,k),0n)-U.reduce((s,j)=>s+p(j,k),0n));
 const e=BigInt(D-L+1); // twice d
 if(2n*b[3]+3n*e*b[2]||-5n*e**3n*b[2]+5n*e*b[4]+2n*b[5]!==120n*t)throw Error("lever identity");
}
console.log("verified",fixtures.length);
```
