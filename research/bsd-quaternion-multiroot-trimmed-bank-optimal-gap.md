# A sharp fault-tolerant quaternionic triangle bank with no root-only triples

[Euler's two-dimensional root grid](https://github.com/eliottcassidy2000/math/blob/a7066bdefaebf8a59e923658c583d97caaaa45f2/research/euler-bsd-quaternion-root-star-no-log-optimal-gap.md) removes the harmonic loss for an exact **single** root. The [multiple-root distance calculation](https://github.com/eliottcassidy2000/math/blob/ee03f9c1e55fbe1f1b0cec2d353d5fb1aee74d/research/bsd-quaternion-tournament-noisy-triangle-bank.md) tolerates damage but originally included triples entirely among the roots. Combining the two gives more if those triples are not read at all.

Take k roots and m leaves, 1≤k≤m, m≥2. Measure the triples meeting **both** shores. This bank has exact switching-class distance **k**. Moreover in the finite quaternionic BSD determinant model, with unit diagonals and imaginary edge labels fixed independently of the tournament, its best uniform gap is of order
```
volume parameter / (k m²).
```
The upper bound allows arbitrary imaginary vectors, not only planar roots. Thus for k of order n (but at most n/2), the bank has linear sign-error distance and a gap of order n⁻³. An error in a magnitude report of less than half the gap does not flip its sign. Larger errors are handled by the distance bound. This is not an arithmetic point-extraction statement.

## Why the trimmed bank retains distance k

In binary edge-difference notation each tetrad's four triangle bits sum to zero. A two-root/one-leaf triangle has **m disjoint estimates**: its own report and the three-report estimate through each of the other m−1 leaves, all using measured triples. This recovers all two-root bits under 2t+f<k≤m. With those exact, a one-root/two-leaf bit has k estimates: use each root's report on the two leaves, correcting it by the two known two-root bits as necessary. They each consume a distinct raw one-root report. The unmeasured root-only bits are then recovered through any leaf.

For distance, a nonzero two-root bit forces at least m bad raw sign differences by the disjoint estimates. If all those bits are zero, any nonzero measured difference has weight at least k: gauge away the star of one root and the only remaining edge differences are between leaves, each observed at every root. A single leaf-edge flip attains k. For k=1 there are no two-root triples and the same last argument applies directly. This is a literal use of the K₄ parity relation, not a replacement for a global height constraint.

## Rational construction from two grids

Put m leaf points (u_i,v_i) and k root offsets (α_r,β_r) on two rational square grids in [0,1/16]², with mesh 1/(16 ceil(√m)) and 1/(16 ceil(√k)) respectively. Use distinct grid points on each shore. For a large absolute C, use these three imaginary-vector labels, still multiplied by the tournament signs:

* **Across shores:** a(1,u_i+α_r,v_i+β_r), with a=1/(C ceil(√(km))).
* **Within leaves:** if c_ij=(1,u_i,v_i)×(1,u_j,v_j), use c_ij/(C m ‖c_ij‖²).
* **Within roots:** for Δ=(α_s−α_r,β_s−β_r), use (0,−Δ₂,Δ₁)/(C k ‖Δ‖²).

All coordinates are rational. Each intra-shore row has bounded small absolute sum: a shell at j mesh steps has O(j) points and reciprocal distance O(grid size/j); summing the shells costs O(m) or O(k), canceled by the denominator. The rectangular block has small Frobenius norm, so by choosing C large the combined off-diagonal operator norm is <1 for all orientations. This uses two-dimensional grid shells in both places, not a one-dimensional harmonic bound.

For a one-root triangle the translated vectors are obtained by a shear S_r of determinant one. Their cross product is S_r^(-T)c_ij, and its dot product with c_ij is at least a fixed positive multiple of ‖c_ij‖² because the shear is small. Its triple-product magnitude is therefore ≫a²/m ≍1/(k m²). For a two-root triangle the last two coordinates of the cross product of the two root-to-leaf vectors are (−Δ₂,Δ₁), independent of the leaf. Its dot product with the root-root label is exactly 1/(Ck) before multiplying by a², so the magnitude is ≍1/(k²m)≥1/(k m²). No constraint on the root-only triples has to be engineered. Multiply these triple-product bounds by the usual factor four times the volume parameter to obtain the signed volume gap.

## Cut upper bound for arbitrary imaginary labels

For each of the three unit imaginary axes, test the Hermitian form using coordinates 1/√k on roots and the chosen unit quaternion divided by √m on leaves. Same-shore contributions have zero real part. By choosing every cross sign to make its contribution nonpositive, the diagonal contribution two forces the sum of absolute axis-components of cross-edge vectors to be at most √(km). Summing over axes bounds the sum of all their norms by 3√(km).

Thus some root has total incident cross norm O(√(m/k)), and at least a fixed fraction of its m leaves have an incident norm O(1/√(km)). Separately apply the same three-axis cut argument inside the leaf block, using magnitude-one coordinates on the two sides of an arbitrary cut and then averaging the cut. The sum of all leaf-edge norms is at most 3m. If every measured rooted triple had triple-product magnitude ≥δ, each pair of the small-norm leaves at that root would require its leaf edge to have norm ≫δkm, since the determinant is at most the product of the three norms. There are Ω(m²) such pairs. The leaf-edge sum therefore forces δ≪1/(k m²), matching the construction.

This combines the [round-robin determinant program](https://github.com/eliottcassidy2000/math/blob/9e86fd47e19005425611fb2f8658a3ebedf43725/research/euler-bsd-quaternion-tournament-prime-grid-margin.md), the [marked root-star's K₄ comparisons](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), and the [one-dimensional harmonic obstruction](https://github.com/eliottcassidy2000/math/blob/aaebe13e281e912a15033f059a763a9ce2fc622e/research/bsd-quaternion-root-star-harmonic-gap-sharp.md). The decisive change is to discard root-only queries once their information can be reconstructed through the opposite shore.

## Small signed-bank audit

```js
console.log((()=>{
let rows=[];for(let n=3;n<=7;n++)for(let k=1;k<=Math.floor(n/2);k++){const f={};let N=0;for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)f[a+","+b]=1<<(N++);
 const x=(a,b)=>f[a+","+b]||0,Q=[];for(let a=0;a<k;a++)for(let b=a+1;b<n;b++)for(let c=Math.max(b+1,k);c<n;c++)Q.push(x(a,b)^x(a,c)^x(b,c));
 let d=Infinity;for(let z=1;z<1<<N;z++){let t=0;for(let q of Q){let u=q&z,h=0;for(;u;u&=u-1)h^=1;t+=h;}d=Math.min(d,t);}
 if(d!==k)throw Error([n,k,d]);rows.push([n,k,Q.length,d]);
}return rows;
})());
```
