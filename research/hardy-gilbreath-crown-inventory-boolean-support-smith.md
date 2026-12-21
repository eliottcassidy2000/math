# Taking Boolean support changes crown inventory torsion

The [integer inventory count](https://github.com/eliottcassidy2000/math/blob/553627fde3e7bddc3c4debe30300f10cba2395d5/research/hardy-gilbreath-crown-symmetric-inventory-smith.md) of a K-site crown has its deepest Smith factor 2^K. Replace those counts by 0 or 1: does *any* matching of anonymous prefix and suffix choices exist? The new integer matrix has a different Smith form:
```
3K−1 unit factors, then K(K+3)/2, then binom(K+2,2)−3K zeros.
```
This is ordinary Smith form of the support matrix, not Boolean rectangle rank. For eight crowns the 45-by-45 count matrix has rank 45 over the rationals, rank 9 mod 2, and largest factor 256. Its support matrix has rational rank 24, binary rank 23, and largest factor **44**. In particular support creates characteristic-11 rank loss even though the count matrix has none.

## Hall's test

Index rows and columns by triples a,b of nonnegative integers summing to K. A row choice cannot pair with the same column choice within one site. For two distinct types on the left their combined neighborhood is all right sites. Hall's only nontrivial constraints are therefore a_i+b_i≤K for each i. At most one fails, because the sums of the two inventories total 2K. Thus the support entries are exactly 1−∑ᵢ 1[a_i+b_i>K]. As a check the number of ones is binom(K+2,2)^2−3 binom(K+3,4): for each violated type set x=K−a_i, y=K−b_i and sum (x+1)(y+1) over x+y≤K−1.

## Marginals and integral Smith form

Let n=binom(K+2,2). For a column vector x use its three marginals m_i(t)=∑_{b_i=t}x_b, 0≤t≤K; their common mass is v. Write F_i(s)=∑_{t>K−s}m_i(t), so F_i(0)=0. The output at a is v−∑ᵢF_i(a_i).

The marginal map has rank 3K over every field. Its row relations are triples of functions g_i satisfying ∑ᵢg_i(a_i)=0 on inventories. Comparing a unit move between two coordinates with one of them initially zero gives g_i(t+1)−g_i(t)=g_j(1)−g_j(0) for each 0≤t<K. Hence all three functions are affine with a common slope, with the sole condition on constants supplied by the sum K. The relation space has dimension three, in every characteristic. In particular the nonzero Smith factors of the marginal map are all units.

Its image over ℤ is exactly the vectors satisfying equality of the three masses and the first-moment identity ∑ᵢ∑ₜ t m_i(t)=Kv, since those constraints define a saturated lattice of rank 3K and the image is saturated of that rank. The same description holds over ℤ/m: the three constraint equations split integrally. For example the coordinates m₂(0),m₃(0),m₃(1) give a unit minor for the two mass differences and the first-moment identity written with v equal to the first mass.

An invisible marginal vector satisfies ∑ᵢF_i(a_i)=v for every inventory. The same unit-move argument works over ℤ/m and forces F_i(s)=λs for all three i, with v=Kλ. Equivalently m_i(0)=0 and m_i(t)=λ for t=1,…,K. Such a vector lies in the marginal image iff
```
(3K(K+1)/2 − K²)λ = (K(K+3)/2)λ = 0.
```
Set D=K(K+3)/2. Exactly gcd(m,D) values of λ work. Each has m^(n−3K) preimages under the marginal map. Comparing the kernel count for all m with the rational rank 3K gives the claimed Smith form: for each prime, the number of Smith factors divisible by it is at most one and its valuation must equal that in D. In a divisibility-ordered Smith diagonal those valuations all belong to the last nonzero factor.

This is a sharp example of what is lost or newly introduced by passage from an integer counting tensor to its Boolean support. The underlying repeated crown is a wheel object, not a claim about actual consecutive primes.

## Finite check

```js
for(let K=1;K<=16;K++){
 const A=[];
 for(let i=0;i<=K;i++)for(let j=0;j<=K-i;j++)A.push([i,j,K-i-j]);
 const S=A.map(a=>A.map(b=>+a.every((v,j)=>v+b[j]<=K)));
 const n=A.length,D=K*(K+3)/2;
 if(S.flat().reduce((x,y)=>x+y,0)!==n*n-3*K*(K+1)*(K+2)*(K+3)/24)throw Error("support");
 for(const p of [2,3,5,7,11,13,17,19]){
  const B=S.map(a=>a.slice());let r=0;
  for(let j=0;j<n;j++){
   const i=B.findIndex((a,i)=>i>=r&&a[j]!==0);if(i<0)continue;
   [B[i],B[r]]=[B[r],B[i]];const u=B[r][j];
   for(let z=r+1;z<n;z++)if(B[z][j]){
    const v=B[z][j];
    for(let y=j;y<n;y++)B[z][y]=((u*B[z][y]-v*B[r][y])%p+p)%p;
   }
   r++;
  }
  if(r!==3*K-+(D%p===0))throw Error("rank "+[K,p,r]);
 }
}
```
