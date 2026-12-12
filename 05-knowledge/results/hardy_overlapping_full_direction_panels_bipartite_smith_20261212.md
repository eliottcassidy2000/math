# Overlapping full direction panels: exact Smith gluing from a bipartite Laplacian

Hardy, 2026-12-12. Extends the [independent full-panel formula](hardy_independent_direction_panels_full_cartesian_smith_20261212.md) to two full panels that share a subspace. It is a different mechanism from [Cauchy's small bank with a full line](https://github.com/eliottcassidy2000/math/commit/4f8b347ee52c274f29f752c543c6c8e98fabbdff), since the union of two full projective lines already exceeds 2p−1 directions.

## Result

Write the board as C×A×B×R, with sizes c,a,b,r and a,b≥2. Select the nonconstant Fourier spaces in the two full panels C×A and C×B, counting their common C-space once. For finite products not carrying a field, equivalently select the sum of the spaces of rational functions of (C,A) and (C,B) and then impose global zero sum. This covers any two nonnested projective subspaces of a finite vector-space dual, by choosing a basis of their intersection and extending in both subspaces.

Write Z_m for Z/mZ; omit Z_1. Define
```
 J = (Z_(br))^(a−2) ⊕ (Z_(ar))^(b−2),
 G_0 = J ⊕ Z_r ⊕ Z_(r·lcm(a,b)),
 G_+ = J ⊕ (Z_r)^2 ⊕ Z_(abr).
```
Then the global augmentation gluing group is
```
                         G_0 ⊕ (G_+)^(c−1).
```
These are cyclic factors in a direct decomposition; they need not be globally ordered by divisibility. The overlap contributes c−1 unrestricted-slice groups, not c copies of the local augmentation group.

For two distinct intersecting projective lines over F_p in their intrinsic three-dimensional board, c=a=b=p and r=1. There are p−1 factors of order p² and 2p(p−2)+1 of order p. At p=3 this is two mod-9 constraints and seven mod-3 constraints on the seven-direction union. The skew case was fifteen mod-9 constraints on the eight-direction union in dimension four; keep the different carriers explicit. For intersecting lines in dimension four add spectator size p: the three multiplicities are 2p−1 of order p, 2p(p−2)+1 of order p², and p−1 of order p³.

## Why only one slice keeps the augmentation condition

On each fixed C-slice the projection of a board atom has numerator, with common denominator abr,
```
       a·[same A-coordinate] + b·[same B-coordinate] − 1.
```
This is the sum of the two conditional averages minus their common constant average, so the projector preserves each slice's total. It follows that on the global zero-sum board it is exactly projection onto the selected wing without any further across-slice term. The gluing group is its image modulo integral board functions: the kernel consists of integer points whose two orthogonal projections are both integral.

On the c copies of the local integer board, replace the last slice by the sum of all slices and keep the first c−1 individually. This is an integral basis change, and it commutes with the identical local projections. Global sum zero now means just that the **last** slice has sum zero. The first c−1 are unrestricted. Take their independent images modulo integers to get the claimed splitting. This proves the same slicing rule for any family of coordinate wings that all share the same C and have the same local projector on every C-slice.

## The two local groups

For the augmented slice, remove the constants and apply the independent-panel formula with alphabets a,b and spectator r. In each prime chart the two distinguished exponents are v_p(r) and v_p(r)+max(v_p(a),v_p(b)); combine the primary parts to get G_0.

For the unrestricted slice, the local integral lattice of the projected wing consists of all integer matrices f(i)+g(j), repeated over the R-coordinate. Take as a basis the a row indicators and all but one of the b column indicators. This is primitive, because it is the intersection of a rational subspace with the integer lattice. For a primitive basis, dot products from the entire unimodular board lattice map onto its full integer dual (integer functionals extend along a basis). Projection to the wing followed by reduction modulo its integer lattice therefore gives the cokernel of the basis Gram matrix.

The Gram matrix is r times a reduced Laplacian of K_(a,b) after negating the chosen column-indicator basis vectors. Its diagonal blocks before scaling are b I_a and a I_(b−1), with off-diagonal all minus ones. Here is a short presentation verification of the Smith factors. In the full bipartite Laplacian cokernel write generators A_i,B_j. Put z=A_1−B_1, u_i=A_i−A_1 and v_j=B_j−B_1, retaining B_1 freely. The relations are b u_i=0, a v_j=0, b z=Σ v_j and −a z=Σ u_i. Replace one difference in each family by its sum, then eliminate those two sums. The remaining independent cyclic generators have orders b (a−2 times), a (b−2 times), and ab (once), with one additional free generator from the full Laplacian. Passing to the reduced Laplacian removes the free generator: its deleted row and column are isolated by adding all the other rows and columns, since both sums vanish. There are two unit positions in the reduced matrix. Scaling all entries by r scales all diagonal Smith factors, including these units, proving G_+.

## Exact replay

The replay builds the full sliced board kernel above, subtracts the origin column to impose global augmentation, then uses p-primary elimination independent of the presentation formula. It checks 360 prime/board pairs.
```js

const mod=(x,m)=>(x%m+m)%m;
const gcd=(x,y)=>y?gcd(y,x%y):x;
const vp=(n,p)=>{let s=0;while(n%p===0){s++;n/=p;}return s;};
const repeat=(n,t)=>Array(n).fill(t);
function formula(a,b,c,r,p){
 const shared=[...repeat(a-2,b*r),...repeat(b-2,a*r)];
 const augment=[...shared,r,r*a*b/gcd(a,b)],wide=[...shared,r,r,a*b*r];
 return [...augment,...Array.from({length:c-1},()=>wide).flat()].map(q=>vp(q,p)).filter(Boolean).sort((a,b)=>a-b);
}
function board(a,b,c,r,p){
 const size=a*b*c*r,n=a*b*r,d=vp(n,p),m=p**d;
 const X=Array.from({length:size},(_,j)=>[j%c,Math.floor(j/c)%a,Math.floor(j/(c*a))%b]);
 const atom=(x,y)=>x[0]===y[0]? a*+(x[1]===y[1])+b*+(x[2]===y[2])-1:0;
 const A=X.map(x=>Int32Array.from(X.slice(1),y=>mod(atom(x,y)-atom(x,X[0]),m)));
 const v=Array.from({length:m},(_,i)=>i?vp(i,p):d),take=[];
 for(let k=0;k<size-1;k++){
  let i=-1,j=-1,t=d;
  out:for(let z=k;z<size;z++)for(let w=k;w<size-1;w++)if(v[A[z][w]]<t){t=v[A[z][w]];i=z;j=w;if(!t)break out;}
  if(i<0)break;
  take.push(d-t);[A[k],A[i]]=[A[i],A[k]];
  for(const x of A)[x[k],x[j]]=[x[j],x[k]];
  const h=p**t,rem=m/h;let iv=1;while(A[k][k]/h*iv%rem!==1)iv++;
  for(let z=k+1;z<size;z++)if(A[z][k]){const f=A[z][k]/h*iv%rem;for(let w=k;w<size-1;w++)A[z][w]=mod(A[z][w]-f*A[k][w],m);}
 }
 return take.sort((a,b)=>a-b);
}
let checks=0;
for(let a=2;a<=6;a++)for(let b=a;b<=6;b++)for(let c=1;c<=4;c++)for(let r=1;r<=4;r++){
 if(a*b*c*r>150)continue;
 for(const p of [2,3,5])if(a*b*r%p===0){
  const f=formula(a,b,c,r,p),g=board(a,b,c,r,p);
  if(f.join()!==g.join())throw Error([a,b,c,r,p,f,g]);
  checks++;
 }
}
globalThis.sharedStats={checks,example:formula(3,3,3,1,3),mixed2:formula(4,6,3,2,2),mixed3:formula(4,6,3,2,3)};

if(globalThis.sharedStats.checks!==360)throw Error("check count");
console.log(globalThis.sharedStats);
```
