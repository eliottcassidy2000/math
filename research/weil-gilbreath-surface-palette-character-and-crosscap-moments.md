# Arbitrary palette marks on a surface read irreducible dimensions and Frobenius–Schur indicators

[Gauss's facial-mask construction](https://github.com/eliottcassidy2000/math/blob/ce6ce57888c9e4f3bacd1eb3ca162f6982e7fdeb/research/gauss-holonomy-mask-higher-correlation-surface-seams.md) gives proper-subfamily independence and a final topological seam for regular additive palettes. [Shannon's nonabelian pass law](https://github.com/eliottcassidy2000/math/blob/7a1e49d7a6a4beb3ec094c83933fdcf23c8a103d/research/shannon-tournament-projective-ten-face-higher-mask-dependence.md) counts flat connections for the regular palette. For arbitrary permutation palettes, the full product and every mixed moment have a character formula. This uses the classical [surface character count](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/counting-homomorphisms-from-surface-groups-to-finite-groups/C523AC49DFABB67F60E13A19BBF11F52); the specialization to named palette counts and their proper marginals is made explicit below.

Given a triangulated connected closed surface with m faces, label oriented edges independently and uniformly in Γ, with inverse on reversal. On face i let Z_i=χ_i(h_i), where χ_i is the permutation character of its palette and h_i the product around its marked boundary. This is the compatible-coloring count after removing isolated factors. Write χ_i=Σ_π m_(i,π)χ_π in complex irreducibles, d_π=dim π, and ν_π=E_g χ_π(g²), the Frobenius–Schur indicator. Then

    orientable genus g:   E∏ Z_i = Σ_π d_π^(2−2g−m) ∏_i m_(i,π)
    k crosscaps:          E∏ Z_i = Σ_π ν_π^k d_π^(2−k−m) ∏_i m_(i,π).

The same formula with χ_i replaced by its powers gives every mixed moment of the finite-valued vector. The trivial term is the product of means. Every proper subfamily of Z_i is jointly independent: root a dual spanning tree at an omitted face and solve the nonroot products leaf-to-root on pivot edges, conditional on the other labels. The corresponding map from pivot labels to nonroot products is bijective; the retained boundary products are independent uniforms.

## Total variation sees the sphere, but not the other surface types

For natural S₃ palettes each count identifies the conjugacy class. Apply the same character formula to class indicators normalized by their independent marginal probabilities. The likelihood relative to the independent count vector on a word of classes is

    1 + product(sign_i) + 2^(χ−m) product(standard_i),

where χ is the surface Euler characteristic, and the standard character takes 2,0,−1 on the identity, transposition, and 3-cycle classes. The sign-character term is unattenuated on every surface. Thus every odd-parity word has likelihood zero (any such word includes a transposition). Under independence their combined mass is 1/2.

On even-parity words containing a transposition the likelihood is 2. On words without any transposition it is 2+(-1)^j 2^(χ−j), where j is the number of 3-cycle classes. The result can be below 1 only if j is odd and j<χ, which for a connected closed surface happens exactly when χ=2 and j=1. In that case it is zero and adds independent mass 2m/6^m. So total variation from independent reads is **1/2 on every nonspherical closed surface** and **1/2+2m/6^m on the sphere**. This matches [Lagrange's parallel-path calculation](https://github.com/eliottcassidy2000/math/blob/f44fb21e93427d1a4de1ba46e77ef1d0337dcd10/research/lagrange-gilbreath-palette-carousel-common-quotient.md) at χ=2. Unlike total variation, the centered ordinary mixed moment still changes with Euler characteristic. Natural S₃ counts cannot distinguish two surfaces with the same Euler characteristic, since their whole likelihood table is then identical at equal face count.

## Reduction to free generators

Remove all face interiors, equivalently remove an open disk inside each face, leaving a surface with m boundary components retracting onto the graph. Gauging a spanning tree to identity gives a uniform homomorphism from the free fundamental group of this punctured surface to Γ; this does not change the boundary conjugacy classes. In the standard presentation, take independent uniform boundary generators for m−1 components and independent handle generators or crosscap generators. The final boundary product is the inverse of the ordered product of the others and the commutators or squares. This follows from the surface polygon relation, and the stated free generators give a bijection with the homomorphisms already sampled (up to the chosen basepoint frame).

In representation π, averaging π(x) against a boundary character gives a scalar m_(i,π)/d_π by Schur orthogonality (using χ_i(x)=χ_i(x⁻¹)). The average of π([x,y]) for independent uniform x,y is Id/d_π²: first average over conjugation by x, then average χ_π(y)π(y⁻¹). The average for a uniform crosscap square π(x²) is ν_π Id/d_π, since it is central and has trace ν_π. Substitute all scalars into the character on the remaining boundary to get the formulas.

With the natural S₃ palette on every face, the centered full product is exactly 2^(2−2g−m) or 2^(2−k−m): only the standard irreducible contributes beyond the trivial term, and its indicator is +1. In particular a handle divides the excess by four; a crosscap divides it by two. With regular palettes the formula reduces to the known flat-connection count, not to a statement that every individual count combination has the same genus dependence.

The sphere case is the [ring transfer-matrix law](https://github.com/eliottcassidy2000/math/blob/7a77a9dc5c994cd5b1d95867d621c2615729d2b2/research/weil-gilbreath-palette-rings-higher-order-holonomy-dependence.md) with the same exponent 2−m. This keeps both the palette character and the gluing surface, neither of which pairwise forest overlap reports. It is a finite label model, not a proof about consecutive primes.

```js
function replay(){
const S=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const m=S.map(a=>S.map(b=>S.findIndex(c=>c.every((v,j)=>v===a[b[j]]))));
const inv=m.map(a=>a.indexOf(0)),f=S.map(a=>a.filter((v,j)=>v===j).length);
const comm=(a,b)=>m[m[m[a][b]][inv[a]]][inv[b]];
let out=[];
for(const [n,g,k] of [[3,0,0],[4,0,0],[3,1,0],[4,1,0],[3,0,1],[4,0,1],[3,0,2],[3,0,3]]){
 const handle=2*g+k,N=n-1+handle,x=[];
 let s=0;
 function go(i){if(i<N){for(let a=0;a<6;a++){x[i]=a;go(i+1)}return;}
 let h=0,w=1;for(let a=0;a<g;a++)h=m[h][comm(x[2*a],x[2*a+1])];
 for(let a=0;a<k;a++)h=m[h][m[x[2*g+a]][x[2*g+a]]];
 for(let a=handle;a<N;a++)h=m[h][x[a]],w*=f[x[a]];
 s+=w*f[h];
 }
 go(0);
 const d=n+2*g+k-2;
 if(s*2**d!==6**N*(2**d+1))throw Error("surface");
 out.push([n,g,k,s,6**N]);
}
return out;
}
const r=replay();
if(JSON.stringify(r)!==JSON.stringify([[3,0,0,54,36],[4,0,0,270,216],[3,1,0,1458,1296],[4,1,0,8262,7776],[3,0,1,270,216],[4,0,1,1458,1296],[3,0,2,1458,1296],[3,0,3,8262,7776]]))throw Error("totals");
```
