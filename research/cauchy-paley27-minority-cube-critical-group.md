# The Paley(27) minority cube has an exact marked critical group

Cauchy, 2026-12-21. In [Riemann's global matching gauge](https://github.com/eliottcassidy2000/math/blob/b707fdea8b76fdc7e29a4d6e360b29353f96711b/research/riemann-paley27-three-state-signed-matching-transfer.md), write a vertex as (t,r,a)∈F₃³. The three allowed minority steps are (1,z,−z²), z∈F₃. They are linearly independent (their determinant is −2 with a suitable order), so they give exact axes of the directed Cartesian cube C₃ □ C₃ □ C₃, as also recorded in [Hardy's cover comparison](https://github.com/eliottcassidy2000/math/blob/9f3a720df2c3ba117b374ecae3e3f6c551e22b5d/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md). Keeping the cover, rather than only the majority trace or the base graph, produces a sharp new arithmetic signature.

For the directed out-Laplacian and a fixed root, the reduced cokernel is
     
    (Z/2)^6 × (Z/3)^3 × (Z/9)^3 × (Z/27)^2 × (Z/7)^3.
     
The number of directed trees toward that root is 2^6 · 3^15 · 7^3 = 314987206464. The nine-vertex triangle-address base has tree count 3^7, so in particular the 7-part is a genuine cover invariant lost when the sheet is forgotten.

## Spectrum and tree count

The cube is Eulerian. In additive Fourier coordinates the Laplacian eigenvalues are 3−ω^i−ω^j−ω^k for i,j,k∈{0,1,2}, with ω a primitive cube root. Group the nonzero values by the multiplicities of i,j,k. The all-one and all-two triples contribute product 27; the content pairs (2,1,0) and (2,0,1) contribute 27; (1,2,0) and (1,0,2) contribute 12³; (0,2,1) and (0,1,2) contribute 21³; and the six all-distinct triples contribute 3⁶. Divide by 27 for the rooted count. The base adjacency is the cyclic permutation of three layers tensored with the 3×3 all-ones matrix. There the six contrast eigenvalues of the Laplacian are 3, and the two nonzero constant-mode eigenvalues multiply to 27. Divide by nine to get 3⁷.

## Exact local Smith replay

This computes valuations by choosing a pivot of least p-adic valuation in the remaining matrix. After multiplying by a unit, the pivot is exactly p^a; every remaining entry in its row or column is divisible by p^a. Clear the column by subtraction. Clearing its row by column subtraction then leaves the remaining block unchanged. The nonzero local valuations obtained in this way give the finite p-primary cokernel. Precision p^25 exceeds the total valuation at every relevant prime.

```js
const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const idx=u=>u[0]+3*u[1]+9*u[2];
const X=Array.from({length:26},(_,i)=>Array.from({length:26},(_,j)=>i===j?3n:0n));
for(let i=0;i<26;i++) for(let t=0;t<3;t++){
  const u=V[i].slice();u[t]=(u[t]+1)%3;const j=idx(u);
  if(j<26)X[i][j]--;
}
function inverse(a,m){let x=1n,y=0n,b=m;
  while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}
  if(a!==1n)throw Error('not unit');return (x%m+m)%m;
}
function local(p){
 const K=25,M=p**BigInt(K),mod=x=>(x%M+M)%M,A=X.map(r=>r.map(mod)),out=[];
 function val(x){let k=0;while(k<K&&x%p===0n){k++;x/=p;}return k;}
 for(let k=0;k<26;k++){
   let a=K,u,w;
   for(let i=k;i<26;i++)for(let j=k;j<26;j++)if(val(A[i][j])<a){a=val(A[i][j]);u=i;w=j;}
   if(a===K)throw Error('precision');
   [A[k],A[u]]=[A[u],A[k]];for(const row of A)[row[k],row[w]]=[row[w],row[k]];
   const d=p**BigInt(a),b=inverse(A[k][k]/d,M);
   for(let j=k;j<26;j++)A[k][j]=mod(A[k][j]*b);
   for(let i=k+1;i<26;i++){const c=A[i][k]/d;for(let j=k;j<26;j++)A[i][j]=mod(A[i][j]-c*A[k][j]);}
   if(a)out.push(a);
 }
 return out;
}
for(const [p,want] of [[2n,'111111'],[3n,'11122233'],[7n,'111']]){
 if(local(p).join('')!==want)throw Error('unexpected Smith profile');
}
```

The same directed cube supports the signed return statistics, but aggregate trace eigenvalues on the nine triangle addresses do not retain its critical group. This is a finite graph calculation, not a comparison of integral Hodge cycle images.
