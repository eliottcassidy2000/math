# A conic is the first cross-fiber angular gluing test at reciprocal weight one

The [one-fiber carry theorem](https://github.com/eliottcassidy2000/math/blob/36e377085dee1613f9d3e6a5defa3a56a0bca214/research/scalar-angular-minimal-carries-reconstruct-affine-child-incidence.md) recovers affine incidence in each parent fiber. This note asks when the first relaxed transpose test can correlate **different** fibers instead of recovering only independent copies.

Work in B=(Z/p^b)^r, p odd, with transpose angular weight j and reciprocal degree k=p−1−j. Alter only marks of one order p^d, d≥2, at one digit before their isolated threshold p^(rb−d). Assume the chosen fibers have pairwise different reduced projective directions mod p.

* If at most **j+2** fibers participate, the carry space is the direct sum of the independent affine moment kernels in the separate fibers. More generally, at a chosen parent it suffices that the other participating directions lie on at most j+1 distinct projective lines through it.
* At d=2 and weight j=p−2, the bound is **sharp in the number of fibers**: the p+1 directions of a smooth plane conic support exactly one additional coupling dimension modulo the independent kernels. Two children in each fiber suffice, and any representative of the nonzero coupled part needs at least two in every fiber. This works in any balanced rank r≥3.

## Why small families decouple

The reciprocal inverse reduces this first relaxed transpose test exactly to vanishing of the unweighted order-d columns mod p, as in the single-fiber note. For a parent with primitive generator u, write its children as u+p^(d−1)z in a fixed complement. Choose a reduced normal L with L(u)=0. If also L(w)≠0 for every other active parent direction w, lift the normal to a primitive row annihilating u modulo p^(d−1) and adjust its last pairing digit freely. None of the other fibers contributes, already by the mod-p test. The equations are
```
sum_z W(z) (L(z)+c)^k=0  for every c in F_p.
```
They imply that the homogeneous moment polynomial M_ell(L)=Σ_z W(z)L(z)^ell vanishes for all such normals for every 0≤ell≤k. Work on the dual tangent vector space L(u)=0 and multiply by the product of the distinct nonzero linear forms L↦L(w), with proportional factors counted only once. This product times M_ell vanishes at every point. Its homogeneous degree is ≤ k+j+1=p. A homogeneous polynomial of degree at most p that vanishes on the full F_p-grid is zero: below p this is the usual reduced-polynomial uniqueness; at degree p its pure pth powers reduce to distinct linear monomials, while all mixed monomials are already reduced. The product is nonzero, so all moments vanish identically. Polarization, with ell! a unit, gives precisely the separate affine polynomial moments. The converse follows by applying the one-fiber criterion to each fiber.

## The conic couples its tangent directions

Take the p+1 parents u_t=(1,t,t²), t∈F_p, and u_∞=(0,0,1) in a common projective plane, with d=2. At k=1 the data at a parent are its total S_u and vector first moment M_u in the child complement. A tangent normal isolates its unique parent at mod p. Varying the last row offset there forces S_u=0 and forces M_u to be tangent modulo u. In ambient rank >3, the normals extending the same plane tangent can vary freely off the plane, which also forces the outside moment coordinates to be zero.

Write the tangent moment directions as
```
v_t=(0,1,2t),   v_∞=(0,−1,0).
```
A finite secant through s and t has normal (st,−(s+t),1); its readings of v_t and v_s are t−s and s−t. The secant through t and infinity has normal (−t,1,0), giving 1 and −1. Hence the secants force all tangent multipliers to be equal. Conversely a common multiplier passes every row: tangents kill its moment, secants give opposite values, a normal that misses the conic has no read, and a normal vanishing on the whole ambient plane kills all the retained moments. Contributions from all constant offsets disappear because S=0. Taking +1 on child v_u and −1 on child 0 in each fiber realizes the nonzero coupling. The preceding argument proves uniqueness modulo the independent moment kernels. At p=3 this is a four-parent projective quadrangle; at p=5 it is a six-parent conic, with 8 and 12 child changes respectively.

This is a genuine **cross-parent comparison** of tangent moments: local incidence alone does not give the equality of all their multipliers. It does not assert a full coordinate system on the chart or a projective Lean lift.

## Exact finite replay

Constructs the actual first-digit reciprocal equations on the conic fibers, with ordinary integer dot-product carries before reduction, and verifies the one-dimensional excess at p=3,5,7.

```js
const examine=(p,j,U)=>{
const r=U[0].length,tuples=Array.from({length:p**r},(_,k)=>Array.from({length:r},()=>{let e=k%p;k=Math.floor(k/p);return e;}));
const C=U.flatMap(u=>tuples.filter(z=>z[u.findIndex(x=>x)]===0).map(z=>[u,z]));
const mod=x=>(x%p+p)%p,pow=(x,n)=>{let a=1;while(n--)a=a*x%p;return a;};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
let basis=new Map();
for(const l of tuples.filter(x=>x.find(y=>y)===1))for(const m of tuples){
 let row=C.map(([u,z])=>{let t=dot(l,u);return t%p?0:pow(mod(t/p+dot(l,z)+dot(m,u)),p-1-j);});
 for(let i=0;i<row.length;i++)if(row[i]){
   const q=basis.get(i);
   if(!q){const a=pow(row[i],p-2);row=row.map(x=>x*a%p);basis.set(i,row);break;}
   const a=row[i];for(let k=i;k<row.length;k++)row[k]=mod(row[k]-a*q[k]);
 }
}
return {marks:C.length,rank:basis.size,kernel:C.length-basis.size};
};
for(const p of [3,5,7]){
 const U=Array.from({length:p},(_,t)=>[1,t,t*t%p]); U.push([0,0,1]);
 const a=examine(p,p-2,U.slice(0,-1)),b=examine(p,p-2,U);
 if(a.rank!==3*p||b.rank!==3*(p+1)-1)throw Error([p,a,b]);
}
```

Three atlas routes: [the pair-carry tree](https://github.com/eliottcassidy2000/abstract-structures/blob/bb81142444f757a092133eaa1565db8847ee2b95/translations/absolute-shtuka/angular-pair-carries-decode-projective-tree.md) identifies the parent address; [the tangent-line carry dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/494d1ff42c4b86a8ec487f37876fd57d3bc46a61/translations/absolute-shtuka/angular-many-mark-carries-recover-affine-tangent-lines.md) identifies incidence within one fiber; and [Farey dart gluing](https://github.com/eliottcassidy2000/math/blob/ab9f80616a6ca2d9935ef19fc7f3e1b6126bb5f7/research/chanpak_farey_darts_projective_gluing_20261213.md) motivates keeping both ends of a seam rather than identifying their separate labels. The conic gives an exact next layer, not an identification with tournament or projective source structures.
