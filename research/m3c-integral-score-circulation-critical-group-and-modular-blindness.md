# The integral obstruction in the M3c score–circulation split

The [real score and circulation formula](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md) divides by n to put an arbitrary skew edge chart into score and circulation coordinates. Over integers or residue rings that division creates a precise obstruction, even when every triangle read is known. This is the additive critical group of the complete comparison mesh, not the separate nonunit rank-two pivot problem.

Write E for the integer skew edge charts on n labelled vertices, div(S)=S1, G for integer differences S_ij=x_i−x_j, and C for zero-divergence charts. Then
```
E/(G+C) ≅ (Z/n)^(n−2).
```
More explicitly, an edge chart splits integrally iff **all vertex divergences agree modulo n**. If they agree, fix x_o=0 and put x_i=(div(S)_i−div(S)_o)/n. Its gradient has the needed divergence, since the sum of the divergence coordinates is zero. Conversely a gradient has divergence n x_i−Σx, so its divergence addresses all agree mod n. In general div:E→{d∈Z^n:Σd=0} is onto by using only edges incident to the root. On this zero-sum group the homomorphism d↦(d_i−d_o)_{i≠o} mod n maps onto the zero-sum vectors over Z/n (lift a zero-sum vector and adjust one coordinate by a multiple of n). Its kernel is exactly the integrally splittable subgroup. This proves the quotient without dividing by n inside a residue ring.

## Residue rings: exact failure and exact ambiguity

Let R=Z/N and g=gcd(n,N). The integral lattice quotient can be reduced modulo N: the root-anchored reduced Laplacian has Smith diagonal (1,n,…,n), since its integral cokernel was just computed. Consequently:
- A score/circulation split exists iff the divergences all agree modulo g. This follows also by adjusting an integral zero-sum lift of the divergence by N times a zero-sum vector so that its integral class vanishes; in the quotient (Z/n)^(n−2) this is exactly divisibility by g.
- When a split exists, exactly g^(n−2) anchored score vectors provide it. Their differences lie in the kernel of the reduced Laplacian over R, whose unit factor has no kernel and whose n-factors each have g solutions.
- In fact, even without stipulating that a split exists, the **whole data set of vertex divergences and every labelled triangle curl** leaves exactly g^(n−2) edge charts in the fiber of any realizable observation. The difference between two charts with matching curls is a gradient: set x_o=0 and read x_i from the root edges, then each root triangle determines the remaining edge. Matching divergences says this gradient lies in the same reduced-Laplacian kernel. Anchoring makes different vectors into different edge charts.

This gives a concrete difference from the real score diagram: over a ring with g>1, the complete list of triangle tests and row sums does **not** determine the margins. Each cyclic degree of freedom has as many choices as the return x→x+n has cycles on Z/N, but the choice of coordinates requires a Smith frame; no canonical orientation identification is implied. It is also distinct from the [local frieze pivot gauge](https://github.com/eliottcassidy2000/math/blob/1f3678f22f9af778b9e4de6c14426f4ab9bddac8/research/frieze-nonunit-pivot-sl2-gauge-orbits.md), which retains the two-row realization rather than seeking a scalar-potential split.

**Small tests.** The transitive four-vertex unit tournament has divergences (3,1,−1,−3); it does not split over Z/4. There are nevertheless 16 distinct edge charts in the fiber of its divergence-and-triangles observation over Z/4. An explicit invisible gradient is the difference chart from anchored scores (0,1,1,2) modulo 4: the total score is 0 mod 4 and its triangle curls and divergence are zero, while the edge chart is nonzero. These modular charts need not all be sign-only tournaments. The result does not force a boundary, a wire, or an equal-area tiling.

## Replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,N)=>(a%N+N)%N;
for(const [n,N] of [[3,2],[3,3],[4,4],[5,5],[6,4],[6,6],[7,4]]){
 const g=gcd(n,N);let count=0;
 for(let b=0;b<N**(n-1);b++){
  let t=b,x=[0];
  for(let i=1;i<n;i++){x.push(t%N);t=Math.floor(t/N);}
  const sum=x.reduce((a,b)=>a+b,0);
  if(x.every(v=>mod(n*v-sum,N)===0))count++;
 }
 if(count!==g**(n-2))throw Error([n,N,count]);
}
```
