# Repeated label pairs cannot make K3,3 beat the planar prism

The [five-label comparison](https://github.com/eliottcassidy2000/math/blob/fd04ff2f4b2b78b2aab9387da315f9c24921d673/research/hadamard-gilbreath-k33-two-matroid-torsion-bound.md) has two nonplanar cases. [Euler bounded injective readings near equal weight](https://github.com/eliottcassidy2000/math/blob/1c71c6b09f1d4efb28543dfe63f54fdac2ab6b3b/research/euler-gilbreath-k33-injective-common-minors.md). Here the entire **repeated label pair** case is excluded, with no weight restriction.

After extreme-point reduction of the nine route vectors to pure label roots, suppose two routes e,f use the same unordered pair. A determinant term containing both vanishes, regardless of their signs. The absolute determinant is bounded by the unsigned K3,3 cotree polynomial with terms containing both e and f deleted. Holding the other weights fixed, this positive polynomial is affine in a_e with a_e+a_f fixed: there is no mixed term. Its maximum is at an endpoint. Thus the determinant is bounded by the unrestricted K3,3 cotree polynomial with at least one edge assigned weight zero.

By edge transitivity choose the zero edge to be (0,0). The stabilizer has two orbits on the other eight edges: four share an endpoint with it, and four do not. Log determinant concavity, applied to the weighted circulation Gram matrix, makes the maximizing weights constant on each orbit; write them a,b, with 4(a+b)=S. The cotree polynomial on these two weights is
```
b^4 + 8ab^3 + 20a²b² + 16a³b.
```
For a short count, a cotree of four of the eight edges is retained exactly if its five-edge complement (including the marked edge) is connected. The following replay establishes the coefficients without assumptions on the route labels.
```js
const E=Array.from({length:9},(_,i)=>[Math.floor(i/3),3+i%3]), p=[0,0,0,0,0];
for(let m=0;m<256;m++){
  const A=E.map((_,i)=>i).slice(1).filter(i=>m&(1<<(i-1)));
  if(A.length!==4)continue;
  let c=[0,1,2,3,4,5];
  E.forEach(([u,v],i)=>{if(!A.includes(i)){const a=c[u],b=c[v];c=c.map(t=>t===b?a:t)}});
  if(new Set(c).size===1)p[A.filter(i=>i<3||i%3===0).length]++;
}
if(p.join()!=="1,8,20,16,0")throw Error(p);
```
Put t=4a/S. The normalized polynomial multiplied by 256 is (1−t)(1+t)^2(1+3t), with derivative 4(1+t)(1−3t²). Its exact maximum is 4/3+8/(3sqrt(3))<3. The sharp planar benchmark is 3S⁴/256. In particular, for large m a nonplanar optimizer can beat the prism only with **nine distinct unordered label pairs and uneven weights**. This excludes repeated-label extremal certificates, not the mixed route vectors individually: for any fixed weights, to optimize the absolute determinant one can choose pure roots, so any improvement must possess the stated distinct-root certificate.
