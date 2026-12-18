# First binary Witt digit: a fixed joint bank can have a separable rank gap

Follow-up to the [contextual quotient and Eggert calculation](https://github.com/eliottcassidy2000/math/blob/48d12c3a7049c8ec70afd705ca058fd3426aec14/research/witt-unrestricted-joint-carry-eggert-bridge.md) and [Hardy's socle converse](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5e4329285cb2e7df71746dc271528e8cb017b10e/sources/hardy-witt-unrestricted-joint-carry-eggert-socle-reduction.md). The converse by quotient size is exact for one-leg flattening (an input register). It is not automatically a converse for the count of rank-one product terms. A fixed normalized bank already distinguishes the two notions at m=2.

## Two names over any characteristic-two field

Keep F(x²)=e_1, F(y²)=e_2, F(xy)=a e_1+b e_2. At this digit every admissible positive-factor read vanishes outside the degree-(1,1) block. The two coefficient matrices are
```
M_1 = [[1,a],[a,0]],  M_2 = [[0,b],[b,1]],
det(s M_1 + t M_2) = a² s² + s t + b² t².
```
Every left flattening has rank 2: if a linear probe has nonzero coefficients u,v, its square reports (u²,v²) ≠0. The exact two-factor tensor rank is 2 iff the determinant splits over the ground field, and 3 otherwise. For the lower bound at rank 2, the independent slices would have to span two independent rank-one matrices. Conversely, two distinct projective zeros of the determinant provide exactly such matrices. The roots are distinct in a splitting field, as seen from the cross coefficient; when a=0 the form splits directly. The three-product upper bound uses u u′, v v′, and (u+v)(u′+v′) to form the mixed term. If a≠0, the splitting condition is z²+z=(ab)², by dehomogenizing and putting z=a²s; equivalently ab is in the image of z↦z²+z.

Over F₂, the four corrections (a,b) have exact ranks 2,2,2,3, while every flattening rank stays 2. The exceptional bank has determinant s²+st+t². For that bank M_1^(-1)M_2 has matrix [[1,1],[1,0]], of order 3; it acts on the three nonzero binary vectors as a directed triangle. Extending the field to F₄ splits the *unchanged* tensor into two products. This is a separable determinant obstruction, not the purely inseparable field extension needed to choose a different scalar one-line Witt correction.

The archive's [marked tournament GRH pencil](https://github.com/eliottcassidy2000/math/blob/f6ee13e138928fda43e565aed4969b9572442eee/research/grh-cayley-tournament-multiradius-pencil-and-multiplicity.md) also retains two matrices on shared labels and reads their relative operator. The preserved feature here is the common matrix pencil, not its analytic pole estimates.

## Arbitrarily many names: field multiplication inside the normalized bank

Identify the d-dimensional degree-one probe space over F₂ with E=F_(2^d). On positive probes define the only nonzero block by
```
B(x,y) = Frob_E^(-1)(xy).
```
Then B(x,x)=x, so the basis square marks are normalized. In fact any symmetric bilinear matrix with these diagonal basis values is realized by choosing the old mixed coefficients y_i y_j, and setting all higher old terms to zero. The tensor is field multiplication with an invertible output change; its one-leg flattening is d.

Every tensor decomposition over F₂ requires at least 2d−1 product terms. Indeed, kill d−1 first-leg linear forms on a common nonzero x. Multiplication by x on E is invertible, so at least d of the remaining terms must survive. If fewer than d−1 terms were present to begin with, that already contradicts rank d of multiplication by 1.

Over an extension K of F₂ it has exact rank d iff the degree-d finite field splits over K (equivalently K contains a copy of F_(2^d)). Sufficiency is coordinatewise multiplication on E⊗K ≅ K^d. For necessity, if a d-term decomposition exists, normalize by its product-at-1 operator. Writing multiplication by x as U diag(ℓ_i(x))V, the equality L_1=I forces the two frames U,V invertible and every ℓ_i(1) nonzero. It follows that all L_x diagonalize in the same frame. In particular multiplication by a primitive generator has d eigenvalues in K, so its original separable minimal polynomial splits there. For K=F_(2^s), rank d occurs exactly when d divides s.

Thus the contextual dimension obstruction and exact bilinear complexity are genuinely different, even in the same finite Witt chart. This does not show that a hypothetical Eggert counterexample for these quotients would also beat the minimum tensor rank, nor is it a global descent comparison.

## Exact binary two-name replay

```js
const masks=[];
for(let a=1;a<4;a++)for(let b=1;b<4;b++)for(let c=1;c<4;c++){
 let t=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)
 if((a>>i&1)&&(b>>j&1)&&(c>>k&1))t|=1<<(4*k+2*i+j);
 masks.push(t);
}
let hits=new Set([0]),r=0,rank=Array(256).fill(null);rank[0]=0;
while(hits.size<256){r++;const H=new Set(hits);for(const x of hits)for(const y of masks)H.add(x^y);
 for(const x of H)if(rank[x]===null)rank[x]=r;hits=H;
}
const out=[];
for(let a=0;a<2;a++)for(let b=0;b<2;b++)out.push(rank[(1|(a?6:0))|((8|(b?6:0))<<4)]);
if(out.join()!=="2,2,2,3")throw Error(out);
console.log(out);
```
