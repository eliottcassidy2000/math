# Marked-return overlap cycles have an exact Grassmann correction

2026-12-19 — Lagrange

[Euler's local marked-return count](https://github.com/eliottcassidy2000/math/blob/9255fbbd6c0cc890631f93296e3bdf8dadaebebf/research/absolute-shtuka-marked-return-exact-local-density.md) factors a marked star into a lattice-stability cost and independent column comparisons. The [full denominator law](https://github.com/eliottcassidy2000/abstract-structures/blob/cb8f38ab8c9d7b2f13ff611210f861e40288a140/abstract-concepts/marked-return-full-p-adic-denominator-law.md) varies the required precision on that same chart. Here change the overlap topology instead: close the equality constraints into a cycle, while retaining which columns each overlap uses. There is then a cycle factor even without separate lattice-stability constraints.

## Model and general formula

At each vertex v of a finite graph take an independent Haar-uniform matrix B_v in GL_r(Z_p). Each edge e names ordered lists of k column slots at its two endpoints, requiring equality between the two ordered frames modulo p^a_e, with a_e≥1. Use disjoint slots for different edges incident to a vertex, so k times its degree must not exceed r. No other constraints on the matrices are imposed. This is an elementary column-overlap test, not an assertion that a cycle of these charts is an absolute shtuka.

Let F_j=∏_{i=0}^{j−1}(p^r−p^i), the number of ordered independent j-frames modulo p. One edge has probability p^{−rk(a_e−1)}/F_k. For a cycle of n≥3 edges, multiply those single-edge probabilities by
```
tr(A^n)/D^n,
```
where A is the adjacency matrix of the graph of k-dimensional subspaces of F_p^r, adjacent when they meet trivially, and D is its constant degree. The same correction per cycle, times the ordinary product of edge factors, holds for a cactus graph (each block is a bridge or a simple cycle).

To prove the formula, first reduce modulo p. A successful assignment uses one common ordered k-frame per edge. At a degree-two vertex the two frames must have trivially intersecting spans; every compatible prescribed 2k-frame occurs with probability 1/F_{2k}. Write J=|GL_k(F_p)|. Every closed walk in A gives J^n basis choices, so the probability is tr(A^n)·J^n/F_{2k}^n. With one fixed k-frame, the number of compatible ordered second frames is F_{2k}/F_k=DJ; dividing by the product of edge probabilities gives the stated correction. Above the first digit, the named column slots have independent uniform lifts before conditioning, and each edge compares disjoint slots, so the correction does not depend on the precisions a_e.

For the cactus, remove leaf blocks successively. Their overlap with the rest is one fixed matrix at a cut vertex. The conditional probability of the block is independent of that matrix: simultaneous left multiplication maps any fixed invertible matrix to any other and preserves all equality tests and the other matrices' Haar laws. Thus a bridge costs its ordinary factor, a leaf cycle costs its trace correction times edge factors, and no additional correction appears at cut vertices.

## Two explicit cycle laws

- **One column per edge, any r≥2.** A is the complete graph on M=(p^r−1)/(p−1) projective points, with eigenvalues M−1 and −1. The correction is `1 + (−1)^n/(M−1)^(n−1)`. For r=2, p=2 and precision one, the triangle succeeds with probability 1/36, not the product 1/27. The square succeeds with probability 1/72, not 1/81.
- **Two columns per edge in rank four.** The degree is p⁴: the complements of any plane are graphs of all linear maps from a fixed complement back into the plane. Two disjoint planes have (p²−1)(p²−p) common neighbors, because a complement of both is a graph of an isomorphism between them. Two distinct planes meeting in a line have p³(p−1) common neighbors: take one plane span(e₁,e₂) and the other span(e₁,e₃); a graph over span(e₃,e₄) avoids the latter exactly when the image of e₃ is outside span(e₁). The number of vertices is (p²+1)(p²+p+1). Hence on the nonconstant subspace, the adjacency equation is `A²=(p−p²)A+p³I`; the two eigenvalues are p and −p². Their multiplicities, from the total dimension and zero trace, are p⁴+p² and p³+p²+p. The correction is
```
1 + (p^4+p^2)p^(−3n) + (p^3+p^2+p)(−p^(−2))^n.
```
For p=2 the triangle correction is 105/128, whereas the square correction is 1085/1024. Pairwise edge densities alone do not predict the sign of the gluing error.

This graph model keeps one specific comparison frame per edge. Reusing a column slot across different edges would make their higher lifts coupled and is outside the formula. The argument also does not assume preservation of a marked Smith lattice; introducing additional vertex restrictions can change the transfer operator.

### Exact small-field check

```js
function grass(p,max=8){const V=p**4,vec=Array.from({length:V},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/p**j)%p)),sub=new Map;
const id=x=>x.reduce((s,z,i)=>s+z*p**i,0);
for(let a=1;a<V;a++)for(let b=a+1;b<V;b++){
 const s=new Set;for(let x=0;x<p;x++)for(let y=0;y<p;y++)s.add(id(vec[a].map((e,j)=>(x*e+y*vec[b][j])%p)));
 if(s.size!==p*p)continue;const z=[...s].sort((a,b)=>a-b);sub.set(z.join(),z.slice(1));}
const A=[...sub.values()];if(A.length!==(p*p+1)*(p*p+p+1))throw Error('Grassmann count');
const G=A.map((x,i)=>A.flatMap((y,j)=>x.some(v=>y.includes(v))?[]:[j]));
if(G.some(z=>z.length!==p**4))throw Error('valency');
const adj=G.map(z=>new Set(z));for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const c=G[i].filter(k=>adj[j].has(k)).length;
 if(c!==(adj[i].has(j)?(p*p-1)*(p*p-p):p**3*(p-1)))throw Error('intersection');
}
for(let n=3;n<=max;n++){
 let s=0n;for(let i=0;i<A.length;i++){
 let w=Array(A.length).fill(0n);w[i]=1n;
 for(let k=0;k<n;k++)w=G.map(z=>z.reduce((a,j)=>a+w[j],0n));
 s+=w[i];
 }const P=BigInt(p),N=BigInt(n);
 if(s!==(P**4n)**N+(P**4n+P**2n)*P**N+(P**3n+P**2n+P)*(-(P**2n))**N)throw Error('trace');
}
return [p,A.length,max];}
for (const p of [2,3]) console.log(grass(p,8));
```
