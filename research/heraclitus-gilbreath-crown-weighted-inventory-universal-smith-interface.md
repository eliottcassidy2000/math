# A universal Smith interface using weighted crown inventory edits

The [small Smith reduction for crown slab edits](https://github.com/eliottcassidy2000/math/blob/3655ed876a1ab8e8e287a556e3c4b49b4ed95cef/research/heraclitus-gilbreath-crown-inventory-slab-edits-small-smith-reduction.md) implies a universality statement. It is for the **weighted support** tensor, not the count tensor, not a Boolean edit theorem, and not a statement about prime tapes.

Let B be **any** r×r integer matrix, and choose m≥max(3,r+1) colors and K≥2 sites. Modify the strict anonymous crown support A by adding only terms
```
W_ij [a_i=K][b_j=1],    1≤i,j≤q=r+1,
W = I_q − diag(B,0).
```
In words, edit only monochromatic rows, and on the other shore use only the indicator of level one in a named color. Then the edited inventory matrix has exactly the nonunit Smith factors of B. Its rational rank is mK−r+rank(B); over every field the same formula holds with characteristic-appropriate ranks. There are n−mK additional zero directions from the untouched universal marginal kernel, where n is the inventory count. In particular, arbitrary finite abelian torsion, together with arbitrary additional free directions up to this chosen presentation, is available within this restricted weighted interface.

## Integral proof

Let z_i be the total correction at the monochromatic row i. In an invisible marginal, the affine law forces F_i(s)=λs away from the edited top row level and F_i(K)=λK+z_i for edited colors. Taking a difference gives m_i(1)=λ+z_i. Thus
```
z = W(z+λ 1),
D0 λ + Σ_i z_i=0,    D0=mK(K+1)/2−K².
```
Replace z by x−λ1, an invertible integral shear. This leaves
```
diag(B,0) x = λ 1,
Σ x_i + (D0−q)λ = 0.
```
The last row of the first block eliminates λ with a unit pivot. The moment then eliminates x_q with another unit pivot. The remaining block is exactly B. All eliminations work over any residue ring as well as over the rationals. The saturated marginal map accounts for the n−mK intrinsic kernel directions and gives the stated rank and nonunit Smith factors.

The spare color is essential to this particular construction: its zero block provides a unit equation for λ rather than forcing the global affine moment to interact with B. The construction does not purport to minimize the number of edits.

## Unit-size signed weights already suffice

For a desired cyclic factor d≥1, take d variables. Impose x_i−x_(i+1)=0 for i<d and Σ_i x_i=0. The resulting B has diagonal 1 and all entries in {−1,0,1}. Eliminating the difference equations gives exactly the order-d cyclic group. Use direct sums for multiple cyclic factors and zero blocks for free directions. Then every actual slab weight in W is itself in {−1,0,1}; no large individual numerical weight is required. A weighted entry after several overlapping slabs still need not be 0 or 1, so this is not an arbitrary Boolean realization claim.

The following replay checks 432 characteristic ranks for strict inventories, then compares the edited matrices with their small presentations (cyclic, free and nontrivial two-by-two blocks).

```js
// Run the body inside a function.
function compositions(K,m){if(m===1)return [[K]];let A=[];for(let i=0;i<=K;i++)for(let a of compositions(K-i,m-1))A.push([i,...a]);return A;}
function rank(M,p){M=M.map(r=>r.map(x=>((x%p)+p)%p));let h=0;for(let j=0;j<M[0].length;j++){let i=M.findIndex((x,i)=>i>=h&&x[j]);if(i<0)continue;[M[h],M[i]]=[M[i],M[h]];let q=M[h][j];for(let r=h+1;r<M.length;r++){let z=M[r][j];if(z)for(let s=j;s<M[r].length;s++)M[r][s]=(q*M[r][s]-z*M[h][s]+p*p)%p;}h++;}return h;}

function run(K,B){
 const r=B.length,q=r+1,m=Math.max(3,q),I=compositions(K,m),T=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>+(i===j)-(i<r&&j<r?B[i][j]:0)));
 const A=I.map(a=>I.map(b=>{
  let v=Number(a.every((x,i)=>x+b[i]<=K));
  for(let i=0;i<q;i++)if(a[i]===K)for(let j=0;j<q;j++)if(b[j]===1)v+=T[i][j];
  return v;
 }));
 for(const p of [2,3,5,7,11,13])if(rank(A,p)!==m*K-r+rank(B,p))throw Error([K,B,p].join());
}
for(let K=2;K<6;K++)for(let n=1;n<=6;n++){
 const B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===n-1?1:+(i===j)-+(i+1===j)));
 run(K,B);run(K,[[2,7],[-3,0]]);run(K,[[0]]);
}
return 432;
```
