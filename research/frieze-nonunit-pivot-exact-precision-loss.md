# Exact loss of a frieze gauge mark under reduced precision

Fix a compatible labelled frieze over R_e = Z/p^e, a pivot of minimum edge valuation a<e, and **one** pivot row lattice of Smith exponents b≤c with b+c=a. By the [full-precision gauge count](https://github.com/eliottcassidy2000/math/blob/1f3678f22f9af778b9e4de6c14426f4ab9bddac8/research/frieze-nonunit-pivot-sl2-gauge-orbits.md) there are p^(b+a(n−2)) full SL₂-orbits. Map them to the SL₂-orbits of reductions modulo p^r, for 0≤r≤e. Write k=e−r, B=max(0,b−k), C=max(0,c−k). Then

    number of visible classes = p^[B+(n−2)(B+C)],
    number of full classes above each visible class = p^[b−B+(n−2)(a−B−C)].

This is a fixed-lattice statement: it does not count identifications between distinct high-precision row lattices. Modulus 1 is the trivial endpoint.

## Proof

An invertible coordinate change on the two named pivot columns lets us put the fixed row lattice in Smith coordinates. This does not alter comparisons under left SL₂, at any precision. The full orbit representatives for the pivot can then be taken as diag(p^b,p^c u), with a fixed unit included in u to carry the specified determinant, and remaining multiplier 1+p^(e−a)z, z mod p^b. Indeed the determinant stabilizer of the row lattice frame consists of units congruent to 1 mod p^(e−c), as in the full-precision proof. The other columns are fixed linear combinations of these pivot columns plus independently chosen elements of K=p^(e−c)R_e × p^(e−b)R_e, by the [marked return theorem](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md). The coefficients of the linear combinations are fixed across the family: compare the two normalized edge labels at each added vertex.

On reduction, if r≤c, the second pivot column vanishes and the pivot is independent of z. If r>c, a left matrix carrying one of these diagonal pivots to another must have second diagonal entry u'/u modulo p^(r−c). Its first diagonal entry is 1 modulo p^(r−b), and off-diagonal entries are zero at those respective column precisions. The determinant-one condition then forces u'/u = 1 mod p^(r−c). Conversely that congruence means the two pivot matrices are literally identical at depth r. Since the displayed multiplier differs from 1 first at precision e−a, this leaves exactly p^B different reduced pivot orbits.

For any reduced pivot, its stabilizer fixes the reduction of K pointwise. In the first coordinate direction the stabilizer minus identity vanishes to depth max(0,r−b) and the K source is a multiple of p^(e−c); in the second those exponents are max(0,r−c) and e−b. Each sum is at least r because e>b+c. As the stabilizer fixes the fixed pivot combinations too, it cannot identify two unequal K readings. The two coordinate factors of the reduced K have sizes p^C and p^B. Multiplying and counting the equal fibers proves the formulas.

## Examples and the simplex check

* At p=2,e=3,(b,c)=(1,1), with one extra vertex, mod 4 sees just one class and mod 8 sees eight. The missing three bits are one orientation bit and two column bits. Even though the mod-4 matrices contain nonzero entries, no gauge distinction survives.
* At (b,c)=(0,2) with two extra vertices, at e=3 the mod-4 read sees p² classes, then mod p³ sees p⁴ (the mod-4 phrase is the p=2 instance of mod p²).
* The number of fresh p-ary digits when restoring one level is either 0, n−2, or 2n−3. The long Smith axis appears first with one digit per extra vertex. When the short axis starts contributing, it adds its own vertex digits and one orientation digit together.

The [runner score-plus-curl formula](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md) restores a different loss: with named full edge margins it recovers the edge matrix. Here the edge matrix is already identical across full lifts. No further combination of those same minors, including all tetrahedral relations, restores a dropped gauge digit. This measures a precision bottleneck before attempting to make a physical Mondrian seam carry the data.

## When the row lattice itself is forgotten

Fix the **type** (b,c), not the lattice. Put ell=max(0,min(c,r)−b), and define L_0=1, L_j=p^(j−1)(p+1) for j>0. Multiply the displayed count of visible classes by L_ell. Each visible class has the displayed fixed-lattice fiber size multiplied by L_(c−b)/L_ell. These formulas apply separately to one type, not to a union of overlapping types.

For r>c the row lattice contains p^r Z_p² and is recovered from its reduction, so there are L_(c−b) different readings. For r≤b all rows vanish. For b<r≤c the image, after dividing by p^b, is one primitive cyclic line modulo p^(r−b). It extends to primitive lines modulo p^(c−b) in exactly p^(c−r) ways, by lifting the free parameter in either standard projective chart. All pivots with the same reduced cyclic row lattice are left SL₂ equivalent: their two row coefficients on a chosen generator form a primitive column modulo p^(r−b), and any lift of that column to a primitive vector can be completed to an SL₂ matrix. The orientation mark is invisible in this range since e−r>b. In the same range the reduced K is the p^(e−c)-multiple of the line in the physical two-row frame spanned by that column; the second K direction vanishes since e−b>c≥r. This subgroup is independent of how the column is lifted because e−c>b. The common SL₂ identification therefore preserves the entire visible completion menu, not only its size. The arbitrary compatible fixed coefficients of the other columns introduce no extra mark, since they multiply the reduced pivot columns after this identification.

Direct orbit enumeration with p=2,e=3 and one added column gives, across all primitive type-(0,2) lattices, respectively 1, 3, 12, 24 visible classes at r=0,1,2,3. Their uniform fiber sizes are 24, 8, 2, 1. For type (1,1) the counts are 1,1,1,8. Compare the independent fixed-lattice [filtration](https://github.com/eliottcassidy2000/math/blob/ca2e6d56405a1745b1f08360ffedbc07f8a0d70f/research/frieze-nonunit-pivot-precision-image-exact-filtration.md) and [lifting analysis](https://github.com/eliottcassidy2000/math/blob/0580939a01f2208fd82d89d654c02a2c356bb839/research/frieze-gauge-precision-descent-finite-fibers-shrink.md).

## Gauge-orbit replay

The replay enumerates the canonical family in the case with zero extra edge labels, then compares directly using the full reduced SL₂ action. The proof handles arbitrary compatible extra labels.

```js
function replay(p,e,b,c,r,n){
 const a=b+c,q=p**r,k=e-r, mod=x=>x%q;
 const group=[];
 for(let u=0;u<q;u++)for(let v=0;v<q;v++)for(let w=0;w<q;w++)for(let x=0;x<q;x++)if(((u*x-v*w)%q+q)%q===1%q)group.push([u,v,w,x]);
 const seen=new Map();
 function canonical(cols){let s=null;for(const [u,v,w,x] of group){
   const t=cols.map(([A,B])=>[mod(u*A+v*B),mod(w*A+x*B)]).flat().join(",");
   if(s===null||t<s)s=t;
 }return s;}
 function fill(cols){
  if(cols.length===n){const t=canonical(cols);seen.set(t,(seen.get(t)??0)+1);return;}
  for(let i=0;i<p**c;i++)for(let j=0;j<p**b;j++)fill(cols.concat([[p**(e-c)*i,p**(e-b)*j]]));
 }
 for(let z=0;z<p**b;z++)fill([[p**b,0],[0,p**c*(1+p**(e-a)*z)]]);
 const B=Math.max(0,b-k),C=Math.max(0,c-k),d=B+(n-2)*(B+C);
 if(seen.size!==p**d||[...seen.values()].some(x=>x!==p**(b+a*(n-2)-d)))throw Error([p,e,b,c,r,n,seen.size,p**d]);
 return seen.size;
}
const rows=[];
for(const [p,e,b,c,n] of [[2,3,1,1,3],[2,3,0,2,4],[2,4,1,2,3],[3,3,1,1,3],[2,3,0,0,4]])rows.push([p,e,b,c,n,Array.from({length:e+1},(_,r)=>replay(p,e,b,c,r,n))]);
console.log(rows);
```
