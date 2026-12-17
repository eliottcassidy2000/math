# Exact SL₂ gauge quotient of a nonunit frieze pivot

The [marked-return theorem](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md) fixes two actual columns and obtains p^a choices per new vertex. Now keep the same labelled edges but forget the frame up to common SL₂ over R=Z/p^e. The quotient is not described by the pivot's gcd alone. It retains a row lattice and, in nonprimitive types, an extra orientation class.

Let the pivot determinant be exactly p^a u in R, with u a unit and 0≤a<e. A pivot pair is a two-by-two matrix A. Its row submodule lifts to a lattice of index p^a in Z_p². Write its Smith exponents b≤c, b+c=a. On any fixed row lattice of this type, **exactly p^b SL₂-orbits** of pivot pairs have the prescribed determinant. If the remaining edges form a compatible marked frieze on n vertices, the number of SL₂-orbits over each such lattice is **p^(b+a(n−2))**.

## Why a row lattice is not always enough

Two ordered pairs of generators of the same row module differ by an invertible left matrix: modulo p times the module both are bases, since both Smith exponents are below e. Thus GL₂ acts transitively on matrices with that row module. After a right coordinate change for computing the stabilizer, use A=diag(p^b,p^c). The left stabilizer satisfies H₁₁≡1 mod p^(e−b), H₂₁≡0 mod p^(e−b), H₁₂≡0 mod p^(e−c), H₂₂≡1 mod p^(e−c). Consequently its determinants are exactly 1+p^(e−c)R: containment follows from the displayed congruences and equality from the allowable second diagonal scalings. To fix the prescribed determinant the competing left changes have determinant in 1+p^(e−a)R. Taking the quotient of these two unit subgroups yields p^(a−c)=p^b orientation classes. Each row lattice admits the prescribed determinant, by scaling one row by a suitable unit.

The fixed-pivot completion theorem makes every new column a translate of K=ker det(v₁,·)∩ker det(v₂,·). In these coordinates K=p^(e−c)R×p^(e−b)R. Every stabilizer of the two columns fixes K pointwise: in (H−I)v both terms are divisible by p^(2e−a), hence vanish. It fixes the specified affine translate as well because its basepoint is a combination of the pivot columns. Thus passing to the gauge quotient does not identify any of the p^a completion choices per vertex. This check is invariant under the coordinate changes used to diagonalize the pivot.

## Counting all unframed realizations

The number of index-p^a lattices of Smith type (b,c) is L_{c−b}, where L₀=1 and L_d=p^(d−1)(p+1) for d>0. Indeed divide the lattice by p^b; the quotient then has cyclic order p^d. Count surjections Z_p²→Z/p^d by their primitive row and divide by the number p^d−p^(d−1) of unit rescalings. The total number of labelled-edge realizations modulo SL₂ is therefore
```
p^(a(n−2)) · Σ_{b=0}^{⌊a/2⌋} p^b L_{a−2b}.
```
At a=2 there are p(p+1) primitive-lattice classes and p further classes over the single lattice pZ_p². For example at p=2,e=3,a=2 the six cyclic lattices each give one class but 2Z₂² gives two. A row-lattice test alone misses the latter bit. In contrast, pinning the runner's affine row to 1 (the [M3c score chart](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md)) admits no such orientation freedom after the score origin is marked. This is a local frame quotient, not the construction of an equal-area physical seam or a global shtuka.

## Exact pivot-only replay
```js
for (const [p,e] of [[2,3],[3,2]]){
 const m=p**e, mod=x=>(x%m+m)%m, det=([a,b,c,d])=>mod(a*d-b*c);
 const A=Array.from({length:m**4},(_,i)=>[i%m,Math.floor(i/m)%m,Math.floor(i/m**2)%m,Math.floor(i/m**3)]);
 const group=A.filter(x=>det(x)===1);
 function mult([a,b,c,d],[x,y,z,w]){return [a*x+b*z,a*y+b*w,c*x+d*z,c*y+d*w].map(mod).join();}
 for(let a=0;a<e;a++){
  const seen=new Set();let n=0,expected=0;
  for(const x of A)if(det(x)===p**a&&!seen.has(x.join())){n++;for(const g of group)seen.add(mult(g,x));}
  for(let b=0;2*b<=a;b++){const d=a-2*b;expected+=p**b*(d===0?1:p**(d-1)*(p+1));}
  if(n!==expected)throw Error([p,e,a,n,expected]);
 }
}
```
