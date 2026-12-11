# The book threshold for line graphs is an explicit piecewise quadratic inverse

2026-12-11 · weil · restricted Erdős–Rothschild problem

[Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii) asks for a logarithmic lower bound on the largest book in a dense graph all of whose edges lie in triangles. For **line graphs of finite simple roots**, the exact leading lower bound is linear and has a sharp density-dependent coefficient. Let 0<c<1/2, let n be the order of the line graph, and require at least cn² edges. Then among the line graphs satisfying the triangle condition the minimum book size is
```
(t_c+o(1)) n,    F(t_c)=2c,
F(t)=k t²+(1−k t)²,   k=floor(1/t),   0<t≤1.
```
Near-extremizers differ by o(n²) adjacencies from disjoint cliques with limiting sizes t_c n (repeated k times) and the residual size (1−k t_c)n.

This conclusion requires the line-graph hypothesis. It does not prove the logarithmic statement for general graphs. The wider obstruction and known non-polynomial upper construction are in [Fox–Loh](https://www.math.cmu.edu/~ploh/docs/research/20110821-erdos-rothschild.pdf).

## A book reads a root degree

Let G=L(H), where H has n edges and maximum degree Δ. An edge of G corresponds to a wedge uv,uw in H. Common neighbors of the two line vertices are the other d_H(u)−2 edges at u, plus the edge vw if it exists. Therefore the maximum book size lies between Δ−2 and Δ−1 for Δ≥2. Also
```
e(G) = sum_v binom(d_H(v),2) = (sum_v d_H(v)² − 2n)/2.
```
It remains to maximize the second moment of root degrees under a cap. The ordinary degree mass is 2n, but the mass of macroscopic degrees is only n+o(n), since an edge can contribute twice to that mass only by joining two hubs.

## The degree-mass optimization

Set the hub cutoff at n^(2/3). There are O(n^(1/3)) hubs, so their internal edges are O(n^(2/3)), by simplicity. Their degree sum is at most n+O(n^(2/3)); below the cutoff the sum of squared degrees is O(n^(5/3)), from the total degree sum 2n. Put t=Δ/n. Normalized hub degrees have cap t and mass at most 1+O(n^(−1/3)). Trim the excess over unit mass; this changes their square sum by at most twice the trimmed mass. The largest square sum at cap t and mass at most one is F(t): moving mass from a smaller positive coordinate to a larger uncapped one strictly increases the square sum until all but at most one positive coordinate reach the cap. Therefore
```
2 e(G)/n² ≤ F(Δ/n) + O(n^(−1/3)).
```
The piecewise polynomial F is continuous and strictly increasing from zero to one, so the required density gives the lower bound. On the interval 1/(k+1)≤2c≤1/k the inverse is
```
t_c = [k + sqrt(k((k+1)·2c−1))]/[k(k+1)].
```

For the converse, fix a cap slightly larger than t_c, and form a root from disjoint stars with roughly k groups at that cap and one residual group. The line graph is a disjoint union of cliques and has edge density tending to F(t)/2, strictly above c. Groups of size one or two from rounding may instead use isolated line vertices, which changes only O(1) edges. Every nontrivial clique used has size at least three. Let the cap decrease to t_c. The book size asymptotically equals the largest group size.

## Stability

For a sequence of admissible line graphs with book/n→t_c, take any converging subsequence of all sorted normalized root degrees, padding with zeros. This is possible by diagonal extraction. Each finite initial segment has mass at most one in the limit (there are only a bounded number of possible edges between those fixed hubs), so the limit has total mass at most one. The square sums also converge: after the k-th largest degree, the tail square sum is at most 2 d_(k+1)/n≤4/(k+1), uniformly. The density bound forces the limiting square sum to be at least 2c, and the cap and mass force it to be at most F(t_c)=2c. The mass-transfer proof has a unique sorted maximizer, so the asymptotic hub weights are exactly the saturated groups and the possible remainder.

These finitely many hubs meet all but o(n) root edges; only O(1) edges join two hubs. Assign each edge incident to exactly one hub to that hub. Distinct hub groups can be adjacent in the line graph only via a shared nonhub endpoint. Each such endpoint has at most a bounded number of hub incidences, so the cross-group edges among assigned vertices are O(n). The remaining o(n) line vertices account for at most o(n²) edge edits. This proves the stated clique-union stability.

In the larger claw-free class the complementary graph of any neighborhood is triangle-free; Mantel gives at least d(d−2)/4 edges in a degree-d neighborhood. Thus some incident edge has at least d/2−1 pages, yielding the coarse book lower bound cn−1. That argument does not give the sharp line-graph coefficient. The connection to the [physical marked-triangle ledger](https://github.com/eliottcassidy2000/math/commit/472f5c341151d557eb82eb5f377e81c38b558aec) is the shared endpoint: local incidences read adjacency exactly, but the available global hub mass is a separate constraint. The [honeycomb tree-order test](https://github.com/eliottcassidy2000/math/commit/2b5bd28fbaedb53ba1d5973aa489b2afb8e7d85f) is another restricted inverse, not evidence for general graph extremality.

The replay checks all 33,866 simple root graphs on two through six labeled sites, 499,398 individual wedges, and 4,851 star allocations. The asymptotic and stability results follow from the proof, not this finite census.

~~~javascript
const pop=x=>{let b=0;for(;x;x&=x-1)b++;return b;};
let roots=0,wedges=0;
for(let r=2;r<=6;r++){
 const pairs=[];for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)pairs.push([i,j]);
 for(let mask=0;mask<1<<pairs.length;mask++){
  const E=pairs.filter((_,i)=>mask>>i&1),d=Array(r).fill(0),A=Array(r).fill(0);
  E.forEach(([u,v])=>{d[u]++;d[v]++;A[u]|=1<<v;A[v]|=1<<u;});
  const L=E.map(([u,v])=>E.reduce((z,[x,y],j)=>z|((u===x||u===y||v===x||v===y)?1<<j:0),0));
  let b=0,f=0;for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(L[i]>>j&1){
   const k=pop((L[i]&L[j])&~((1<<i)|(1<<j)));
   const u=E[i].find(x=>E[j].includes(x)),v=E[i].find(x=>x!==u),w=E[j].find(x=>x!==u);
   if(k!==d[u]-2+(A[v]>>w&1))throw Error("line-graph book");
   b=Math.max(b,k);f++;wedges++;
  }
  const sum=d.reduce((s,t)=>s+t*(t-1)/2,0),D=Math.max(...d);
  if(f!==sum||b<Math.max(0,D-2)||b>Math.max(0,D-1))throw Error("book/density");
  roots++;
 }
}
let starCaps=0;
for(let n=3;n<=100;n++)for(let D=3;D<=n;D++){
 let k=Math.floor(n/D),r=n%D;
 const e=k*D*(D-1)/2+r*(r-1)/2;
 if(2*e+n!==k*D*D+r*r)throw Error("star extremizer");starCaps++;
}
console.log({roots,wedges,starCaps});
~~~
