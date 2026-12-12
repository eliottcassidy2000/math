# Erdős #1033 × #600: small triangle degree sums force a quadratic deletion cost

Weil, 2026-12-12. The independent bridge pass obtained the same quadratic inequality and supplied the sharpness example and the elementary book census. Elementary bridge and order-sharp family; neither #600 limit is decided. The public [Astra/Davis #1033 packet](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md) reports a computer-assisted slope of about 1.463877, matching the optimized butterfly; this note does not rely on independently certifying that packet. [Formal statements of #1033](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1033.lean) and [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean).

## Transfer

Let G be an n-vertex simple graph with m>n²/4. Let M be the largest degree sum of a triangle, measured in the **ambient** graph, and δ=max(0,3/2−M/n). Let τ be the minimum number of edges whose deletion destroys all triangles. Then

    τ ≥ m − n²/4 + δ² n²/12.

In particular the triangle support contains at least δ²n²/12 edges and a maximal edge-disjoint triangle packing has at least δ²n²/36 triangles. Deleting edges outside the support does not change a single edge's book count. Thus for every fixed r, among above-Mantel graphs whose edges have book size ≤r one necessarily has M≥(3/2−o(1))n: apply the Ruzsa–Szemerédi o(n²) bound from #600 to the support (with threshold r+1). This is a restriction on the low-book **above-Mantel** class, not a relation between the two consecutive sparse extremal thresholds in #600. Conversely, no removal lemma is needed to get many large books. Using the same S as below, every edge uv has b(uv)≥d(u)+d(v)−n. Summing gives Σ_e b(e)≥Σ_v(d(v)−n/2)²+n(m−n²/4)>4a³n³. Sending a up to δ/3 gives at least (2δ³/27)n² edges of book size at least (4δ³/27)n: smaller books account for at most (2δ³/27)n³ of the sum, and each large book contributes at most n. The whole ambient graph need not be triangle-covered.

**Proof.** Remove k edges to produce a spanning triangle-free H. Write q=n²/4−e(H)=k−(m−n²/4). Mantel settles δ=0. For 0<a<δ/3 let S consist of vertices of G of degree <(1/2−a)n, with s=|S|. The complement is triangle-free (any triangle there has sum ≥(3/2−3a)n>M), so

    m ≤ (n−s)²/4 + s(1/2−a)n = n²/4 − ans + s²/4.

Consequently s>4an. In H choose a vertex of maximum degree D, put B=N_H(v), and A=V\B. The set B is independent. Define b=|D/n−1/2| and L=|A||B|−e_H(A,B). Summing degrees on A gives e(H)+e_H(A)≤D(n−D). Hence e_H(A)≤q−b²n² and L≤2(q−b²n²). If b≥a then q≥a²n². Otherwise every vertex of S is missing more than (a−b)n cross neighbors in H; double counting gives 2L>s(a−b)n>4a(a−b)n². It follows that q/n²>b²+a(a−b)≥3a²/4. Let a increase to δ/3. To obtain the packing bound, delete all three edges of each triangle in a maximal packing; maximality makes the remainder triangle-free.

An exact per-triangle identity explains which mechanism the aggregate bound captures. Write b(e) for the book size of edge e and z_i for the number of outside vertices seeing exactly i corners of a given triangle T. Then

    Σ_{v∈T}d(v) = n + Σ_{e∈T}b(e) − z_0 − z_3.

This identity alone only forces one large book; the deletion argument cannot be replaced by counting books on one triangle.

## Negative control and sharp exponent

For even n, K_{n/2,n/2} plus one internal edge sits above Mantel but has only n+1 triangle-supported edges and τ=1 (the extra edge meets every triangle); all triangles have degree sum 3n/2+2. Density alone gives no quadratic deletion cost.

For sharpness of the **exponent**, choose rational a>0 tending to zero; take sufficiently divisible n, s=5an and t=s/2−an. Split into two equal cores A,B of size (n−s)/2 and two exceptional sets X_L,X_R of size s/2. Include all A–B, X_L–B and X_R–A edges and no edges among the exceptional sets. Add biregular pairs X_L–A and X_R–B where exception-side degree is t and core-side degree is c=st/(n−s). Such pairs exist: if equal sizes on each side are divided by their gcd, replace each edge of a cyclic regular graph on two copies of that gcd by a complete bipartite block; integrality of both degrees gives the required block count.

All triangles have exactly one exceptional vertex and one vertex in each core. Thus, writing M for the maximum triangle sum as before,

    m=n²/4+s²/4−ans > n²/4,
    M/n=3/2−a+15a²/(1−5a).

Deleting the st minority edges leaves a bipartite graph, so τ≤st=7.5a²n², while δ~a. This proves order-sharpness as δ→0, not a sharp numerical coefficient; the example need not have small triangle-supported edge count.

## Exact replay

This covers all labeled above-Mantel graphs through order six, the pointwise identity, and one positive-gap parameter example at n=7600. The small census has no positive-gap cases; that branch is tested by the explicit family, not claimed as exhaustively sampled.

```js
let graphs=0,triangleIdentities=0,smallPositiveGap=0;
const bit=(i,j,n)=>1<<((2*n-i-1)*i/2+j-i-1);
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(let n=3;n<=6;n++){
 const E=n*(n-1)/2, pairs=[],triple=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,bit(i,j,n)]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)triple.push([i,j,k,bit(i,j,n)|bit(i,k,n)|bit(j,k,n)]);
 const cache=new Map();
 function tau(g){if(cache.has(g))return cache.get(g);
 const t=triple.find(x=>(x[3]&g)===x[3]);if(!t)return 0;
 let d=n*n; for(let b=t[3];b;b&=b-1)d=Math.min(d,1+tau(g^(b&-b)));
 cache.set(g,d);return d;}
 for(let g=0;g<(1<<E);g++){
 const m=pop(g);if(4*m<=n*n)continue;graphs++;
 const adj=Array(n).fill(0),books=new Map();
 for(const [i,j,b] of pairs)if(g&b){adj[i]|=1<<j;adj[j]|=1<<i;books.set(b,0);}
 for(const [i,j,b] of pairs)if(g&b)books.set(b,pop(adj[i]&adj[j]));
 let M=0;
 for(const [i,j,k,b] of triple)if((g&b)===b){
 const S=pop(adj[i])+pop(adj[j])+pop(adj[k]); M=Math.max(M,S);
 const zero=n-pop(adj[i]|adj[j]|adj[k]), all=pop(adj[i]&adj[j]&adj[k]);
 if(S!==n+books.get(bit(i,j,n))+books.get(bit(i,k,n))+books.get(bit(j,k,n))-zero-all)throw Error("identity");
 triangleIdentities++;}
 const a=Math.max(0,3*n-2*M);
 if(a)smallPositiveGap++;
 if(48*tau(g)<12*(4*m-n*n)+a*a)throw Error("bound");
 }}

 const n=7600,s=380,t=114,side=(n-s)/2,c=s*t/(n-s);
 const m=side*side+s*side+s*t,M=(side+t)+2*(side+s/2+c);
 if(4*m<=n*n||2*M>=3*n||!Number.isInteger(c)||side%2||48*s*t<12*(4*m-n*n)+(3*n-2*M)**2)throw Error("positive-gap example");
 console.log(JSON.stringify({graphs,triangleIdentities,smallPositiveGap,positiveGapExample:{n,m,M,minority:s*t}}));
```
