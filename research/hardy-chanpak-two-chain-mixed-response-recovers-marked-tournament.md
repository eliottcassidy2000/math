# The richer Chan–Pak extension register recovers its entire marked base

Chan–Pak’s [Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) concerns the raw numbers H of directed Hamiltonian paths. The [extension lattice](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/05-knowledge/results/endpoint_coverage_compiler_20261111/PROOFS.md) obtains the terminal congruence using the full Boolean extension polynomial, and the [endpoint selector](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/05-knowledge/results/session233_composition_20261109/endpoint/PROOF.md) shows why integer endpoint counts alone do not yield the raw target. Here a different top-degree read recovers the missing orientations themselves.

**Theorem.** For n≥3 the labelled extension response, from adjoining n−1 fresh vertices with their incident choices as named coordinates, determines every arc in the n-vertex base. In fact one needs at most n(n−2) specified exact mixed coefficients rather than the entire extension table. The smaller abstract automorphism register cannot retain this information. No bound of n−1 is claimed sharp.

## The odd chain and the isolated old vertex

Fix three distinct old vertices a,b,c. Make an undirected spanning chain P from a to b through every vertex except c, using only free edges (edges incident to a new vertex). This is possible: alternate the n−1 old vertices other than c with n−2 new vertices, then put the last new vertex adjacent to a new vertex inside the chain. Its length 2n−3 is odd. On a chain edge e, let x_e=1 indicate the orientation from a toward b. Outside the chain keep all the other free edges fixed arbitrarily. Let K(a,b;c) be the mixed Boolean difference in all 2n−3 variables, equivalently the coefficient of their full product in the multilinear Hamilton count:
```
K(a,b;c) = Σ_S (−1)^(2n−3−|S|) H(T_extended with x=1_S).
```

Expand the Hamilton count by ordered permutations of vertices. A permutation can contribute to K only if it uses every chain adjacency, because otherwise its indicator is independent of one chain variable. Therefore P appears contiguously in one of its two orders, and c is the first or last vertex. Chain-forward gives coefficient +1; chain-reverse uses the product of 2n−3 factors (1−x_e) and gives coefficient −1. The only other edge is old, so its orientation is part of T and untouched by the probe. If A=[c→a] and B=[c→b], the forward contribution is A+(1−B) and the reverse contribution is −B−(1−A). Thus
```
K(a,b;c) = 2([c→a] − [c→b]).
```
The formula is independent of all unused free orientations. The odd extra edge is what turns two symmetric endpoint options into a signed difference.

## Reconstruction and the tower obstruction

For each c fix an old anchor a≠c and query K(a,b;c) for b≠a,c. A nonconstant out-neighbor row is reconstructed from its differences: choose the additive shift that makes its minimum zero and maximum one. A constant row is either a source or a sink. At least one nonconstant row exists for n≥3, because there is at most one source and one sink; the arcs from that reconstructed row into the constant rows identify which is which. The whole labelled tournament follows.

This is a recovery theorem for a **signed marked coefficient bank**, not a positive construction of arbitrary target counts. The coefficient deliberately subtracts a reversed family, so it cannot be inserted as an unsigned summand in H. It clarifies the automorphism-tower analogy: retaining the full marked action can recover the object, whereas retaining merely the abstract group or scalar H does not give the next extension's oriented response. The corresponding search question is whether special low-order cuts can supply the necessary digits with positive count formulas, not whether an inverse exists for this signed bank.

The replay independently verifies the identity by literal subset Hamilton counting and Boolean differences for every labelled tournament of orders 3 and 4 and every ordered marked triple (1,584 tests).

```js
function H(A){
 const n=A.length,m=(1<<n)-1,D=Array.from({length:1<<n},()=>new Uint32Array(n));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(D[s][i])for(let j=0;j<n;j++)
  if(!(s&(1<<j))&&A[i][j])D[s|1<<j][j]+=D[s][i];
 return D[m].reduce((x,y)=>x+y,0);
}
const ids=n=>Array.from({length:n},(_,i)=>i);
let triples=0;
for(const n of [3,4]){
 const I=ids(n),E=I.flatMap(i=>I.filter(j=>j>i).map(j=>[i,j]));
 for(let code=0;code<1<<E.length;code++){
  const B=I.map(()=>I.map(()=>0));E.forEach(([i,j],k)=>{B[i][j]=(code>>k&1);B[j][i]=1-B[i][j]});
  for(const c of I)for(const a of I)for(const b of I)if(c!==a&&c!==b&&a!==b){
   const old=[a,...I.filter(i=>i!==c&&i!==a&&i!==b),b];
   const P=old.flatMap((i,j)=>j===old.length-1?[i]:[i,n+j,...(j===0?[2*n-2]:[])]);
   const S=P.slice(1).map((j,k)=>[P[k],j]),L=2*n-1,J=ids(L);
   let diff=0;
   for(let m=0;m<1<<S.length;m++){
    const A=J.map(i=>J.map(j=>i<n&&j<n?B[i][j]:+(i<j)));let pop=0;
    S.forEach(([i,j],k)=>{const s=m>>k&1;pop+=s;A[i][j]=s;A[j][i]=1-s;});
    diff+=((S.length-pop)%2?-1:1)*H(A);
   }
   if(diff!==2*(B[c][a]-B[c][b]))throw Error(JSON.stringify({n,code,c,a,b,diff,P}));
   triples++;
  }
 }
}
console.log(triples);
```
