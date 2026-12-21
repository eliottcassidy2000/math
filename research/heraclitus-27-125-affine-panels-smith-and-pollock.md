# From 27 to 125: what the affine crossing panels retain

Put the older [27-point planar-metric/Pythagorean model](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md), [125-label Moore crossing template](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md), and [Pollock/Petersen/Fermat quintic atlas](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/05-knowledge/results/quintic_pollock_29_20261129/README.md) on the same three-coordinate chart. A coordinate count alone does not identify these carriers. In particular the 27-point planar metric drawing is not a planar graph embedding, and the 125-panel is a template for a quotient under additional Moore assumptions, not an actual Moore graph.

## Exact integral crossing spectrum

For an odd prime p let C_p have rows (x₁,x₂,z) and columns (a₁,a₂,c), with one entry when z=a·x+c in F_p. The complete nonzero Smith multiplicities over Z are
```
unit       binom(p+2,3)
p          p³−p²+1−binom(p+2,3)−binom(p,3)
p²         binom(p,3)
zero       p²−1
```
Thus the 27-panel has Smith profile (1^10,3^8,9,0^8). The 125-panel has (1^35,5^56,25^10,0^24). The deepest channels of this *crossing matrix* are 9 and 25, not 27 and 125. This is distinct from the global eigenlattice quotient of a hypothetical Moore graph.

**Reduction.** Over F_p an entry is 1−(z−a₁x₁−a₂x₂−c)^(p−1). In the expansion, each monomial indexed by α,β,γ,δ with α+β+γ+δ=p−1 gives a unit times the row monomial x₁^α x₂^β z^δ paired to the column monomial a₁^α a₂^β c^γ. This is a bijection of both monomial bases of degree≤p−1; all multinomial coefficients are units. The extra constant 1 can be removed by a column operation on the coefficient matrix, since the constant row is already paired to the pure c^(p−1) column. Evaluation on the full cube is injective on these reduced polynomials, by repeated univariate interpolation. Hence the mod-p rank is binom(p+2,3), and the visible panel functions are exactly these degree≤p−1 polynomials.

**Saturation and index.** If D is block diagonal with p² blocks J_p, counting common incident columns gives CCᵀ=p²I+p(J−D); the analogous identity holds on the other panel. Thus the nonzero singular values are p with multiplicity p²(p−1) and p² once. The saturated row-side image Λ is the integer vectors whose p² column sums all agree. If their common sum is s, then CCᵀy=p²y+p(p²−1)s·1. The constant vector belongs to the integral image, by summing over all intercepts at one slope. Hence p²Λ⊆im_Z C and no other torsion prime is possible.

On either side the integral kernel is the constant-on-column lattice with coefficients summing to zero, a copy of A_(p²−1) with lengths scaled by √p. Its covolume is p^((p²+1)/2). To see the index, extend a basis of the saturated domain kernel to an integer basis of the full domain. Projecting the extra basis vectors orthogonally to that kernel gives a lattice of reciprocal covolume in the nonzero domain. Multiplying by the nonzero singular values gives the volume of im_Z C. On the target side the saturated lattice is dual to the corresponding projected lattice, so has volume equal to its kernel covolume. Therefore
`[Λ:im_Z C]=p^(p²(p−2)+1)`.
Together with the mod-p rank and the p² exponent bound this determines both remaining exponents, as stated.

## Three different uses of the 3→5 step

- **Planar/Petersen.** Restrict the affine chart to x=a=0 to get the crossing matching on p labels. If the two matching shores carry the circular steps ±1 and ±2, the p=3 steps coincide and give a four-cycle across the matching. At p=5 they are disjoint and give the Petersen pentagon/pentagram model. For any odd p≥5 this construction avoids three- and four-cycles, but at p>5 it has more than the cubic diameter-two bound of ten vertices. The matching is the preserved operation; cubic Moore is the special p=5 equality, not an interpretation of the whole affine 125 chart.
- **Pollock.** At p=5 the visible functions include the octahedral value O(y)=(2y³+y)/3 mod 5 on any coordinate. It is a cubic, so it can be synthesized by the incidence reads. At p=3 this function is not even well defined on a reduced coordinate: O(y+3)−O(y)=6y²+18y+19≡1 mod 3. It genuinely needs an extra digit (y mod 9 does determine it). This is an exact readout distinction, not a five- or seven-summand theorem.
- **Fermat.** One can separately put the named phase y=2^n mod 5 on a column. The four-step flag y=1 is readable as the degree-four selector 1−(y−1)^4 in the 125-panel image. For n>0 this is the real-quintic split flag for a *prime* Fermat number F_n: modulo 11 the even exponent 2^n runs through 2,4,8,6 modulo 10, giving F_n residues 5,6,4,−1. Only −1 splits in the real quintic of the eleventh cyclotomic field. The phase is supplied, not read from n mod 5, and the flag does not force F_n to be composite.

## Replay

Eliminate over Z/p³, dividing only a pivot's unit part. The exponent bound above makes this precision sufficient.
```js
function factors(p){
const q=p**3, P=Array.from({length:q},(_,i)=>[Math.floor(i/(p*p)),Math.floor(i/p)%p,i%p]);
let a=P.map(([x,y,z])=>P.map(([r,s,t])=>+((z+p*p*p-r*x-s*y-t)%p===0)));
let m=p**3, val=u=>!u?99:u%(p*p)===0?2:u%p===0?1:0, c=[0,0,0];
for(let i=0;i<q;i++){let v=99, j0=-1,k0=-1;outer:for(let j=i;j<q;j++)for(let k=i;k<q;k++){let w=val(a[j][k]);if(w<v){v=w;j0=j;k0=k;if(v===0)break outer;}}
 if(v===99)break;c[v]++;
 [a[i],a[j0]]=[a[j0],a[i]];for(let j=i;j<q;j++)[a[j][i],a[j][k0]]=[a[j][k0],a[j][i]];
 const pv=p**v, unit=a[i][i]/pv;let inv=1;while(unit*inv%(m/pv)!==1)inv++;
 for(let j=i+1;j<q;j++){const l=a[j][i]/pv*inv%(m/pv);for(let k=i;k<q;k++)a[j][k]=((a[j][k]-l*a[i][k])%m+m)%m;}
}return [p,c,q-c.reduce((a,b)=>a+b,0)];
}
if(JSON.stringify(factors(3))!=="[3,[10,8,1],8]"||JSON.stringify(factors(5))!=="[5,[35,56,10],24]")throw Error("panel Smith replay");
```
