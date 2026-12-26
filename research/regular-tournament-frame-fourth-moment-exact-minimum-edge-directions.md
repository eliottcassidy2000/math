# Regular-tournament tight frame: exact all-order minimum fourth moment

**PROVED.** For odd n≥5, normalize each named regular tournament sign vector by sqrt(N), N=binom(n,2). On its cycle-space sphere of dimension D−1, D=N−n+1=(n−1)(n−2)/2, the directional fourth moment has minimum 1/D². Its minimizers are **precisely the 2N signed normalized projections of physical edge-coordinate vectors onto the cycle space**. This strengthens the [all-order regular-frame covariance](https://github.com/eliottcassidy2000/each-problem/commit/cd04ffc7372d640a58327f9a09261bbe26c1dd27) into a classification of an extremum, and excludes a spherical 4-design at every odd order n≥5. For n=3 the cycle space is one-dimensional and both directions trivially minimize.

Let B be an oriented incidence matrix of K_n and P=I−B^T B/n its cycle projector. The uniform regular orientation frame X=x/sqrt(N) has E XX^T=P/D by the cited identity. For unit u in the cycle space, put F(u)=E〈u,X〉^4. Jensen gives F(u)≥(E〈u,X〉²)^2=1/D², equality iff |〈u,X〉|=1/sqrt(D) at every regular tournament. At u=P e/||P e||, 〈u,x〉=x_e/||P e|| with x_e=±1, so equality holds.

## Uniqueness: the integral circulation polytope rules out hidden directions

Let K={x∈[-1,1]^N: Bx=0}. The vertices of K are exactly the regular orientation vectors. To see this put y=(x+1)/2, so By=B1/2 with integral RHS because each degree n−1 is even. At a putative vertex with a fractional edge, the fractional-edge graph cannot have a leaf: the associated integral incidence equation at that leaf would force that edge integral. A nonempty finite fractional graph with minimum degree at least two contains a cycle. Perturbing its fractional coordinates along the corresponding signed cycle by sufficiently small ±ε preserves flow balance and all bounds, contradicting extremality. Hence every vertex is binary; conversely a binary corner cannot be a nontrivial convex combination of other cube points. K is full-dimensional relative to ker B, since it contains a neighborhood of zero in that subspace.

Suppose F(u)=1/D². All K vertices lie on the two supporting parallel hyperplanes 〈u,x〉=±sqrt(N/D). Each is a proper face of K. The average of the vertices at the positive face has some saturated cube coordinate x_e=σ (otherwise it would be relative-interior to K); consequently every vertex on that face has x_e=σ. Likewise every vertex on the opposite face has x_f=τ for some edge f and sign τ.

If e≠f then prescribe x_e=−σ and x_f=−τ. These two distinct edge orientations can always be extended to a regular tournament on odd n≥5. Indeed take a fixed cyclic regular tournament and relabel. For disjoint edges choose any four distinct images and order each pair independently to realize its desired sign. For edges sharing one vertex, choose an image of the common vertex and two appropriate incoming/outgoing neighbors; it has (n−1)/2≥2 neighbors on each side. This produces a regular vertex missing both supposed faces, a contradiction. Hence e=f. The two signs must be opposite because the union of the faces covers all vertices and the single edge has both orientations (or use global converse). It follows that 〈u,x〉 equals σ sqrt(N/D) x_e at **every** regular vertex. Since K has full span ker B, u=σ sqrt(N/D) P e. As ||P e||²=1−2/n=D/N, this is exactly a normalized edge projection. They are distinct up to sign for distinct physical edges, by the same two-edge extension argument. This completes the classification.

The sphere fourth moment is 3/[D(D+2)], strictly above the attained minimum for D>1; the exact discrepancy is 2(D−1)/[D²(D+2)]. In particular the n=5 frame has 20 minimum directions in its six-dimensional span; these are not the 24 orientation points themselves.

## All-order named triangle direction

For a signed directed triangle cycle vector c normalized by sqrt3, its inner product with x is ±1 or ±3, the latter precisely when the triangle is cyclic. Every regular tournament has exactly
```
binom(n,3) − n binom((n−1)/2,2) = n(n²−1)/24
```
directed triangles: each transitive triple has one source, counted by pairs of its outneighbors. Thus a fixed named triangle is cyclic with probability (n+1)/(4(n−2)). Consequently the normalized directional fourth moment equals
```
[1+80·(n+1)/(4(n−2))]/(9N²) = (7n+6)/(3(n−2)N²).
```
At n=5 this is 41/900; compared with the spherical moment the ratio tends to 7/9 as n grows. This named triangle direction is distinct from the absolute edge-projection minimum.

## Exact replay and archival links

All lexicographic edge masks at n=3,5,7: regular board counts 2,24,2640; named triangle cyclic counts 2,12,1056. These verify the exact triangle law at the first three sizes. The following integer enumeration suffices:
```js
for(let n of [3,5,7]){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let a=E.findIndex(e=>e[0]===0&&e[1]===1),b=E.findIndex(e=>e[0]===1&&e[1]===2),c=E.findIndex(e=>e[0]===0&&e[1]===2);
 let R=0,C=0;
 for(let M=0;M<2**E.length;M++){
  let d=new Uint8Array(n);for(let e=0;e<E.length;e++){let [i,j]=E[e];d[(M>>e)&1?i:j]++}
  if(!d.every(v=>v===(n-1)/2))continue;R++;
  let s=2*((M>>a)&1)-1+2*((M>>b)&1)-1-(2*((M>>c)&1)-1);if(Math.abs(s)===3)C++;
 }
 console.log(n,R,C);
}
```
- [Ordinary score-lattice forest polynomial](https://github.com/eliottcassidy2000/each-problem/commit/11050071273a0b108c7a87a69e63edbb62694d47) retains the literal incidence integrality. Here cube-facet coverage, not just covariance rank, certifies uniqueness of minimum fourth-moment directions.
- [Regular five crown](https://github.com/eliottcassidy2000/each-problem/commit/6e0dddee97fc96d6892113fee0dc86bf6da37ad3) concerns antipodal quotient adjacency; edge projections in the dual direction sphere are a different object.
- [Named score erasure signed cactus](https://github.com/eliottcassidy2000/math/commit/4a490d1eb14a2bef1d571e09452600fbedff78b4) also uses exact binary feasibility rather than identifying the integer carrier with its Euclidean span. No statement about all quartic stationary directions or maximum fourth moment is made.
