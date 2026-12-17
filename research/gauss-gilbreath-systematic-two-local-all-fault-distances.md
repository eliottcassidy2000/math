# Exact systematic two-local read budgets at every fault distance

[The systematic three-local distance-four bound](https://github.com/eliottcassidy2000/math/blob/805e23d8760ae0f9e916b9b79b941ae34102bf4b/research/gilbreath-systematic-error-erasure-incidence-sharp-regimes.md) and [the raw fixed-edge cut code](https://github.com/eliottcassidy2000/math/blob/29f79802977b6e6e78b3c4ee343768850236190d/research/gilbreath-dyadic-edge-noisy-parity-codes.md) suggest marking which single-bit reads are compulsory. For m≥1 named free bits, keep all m direct reads, and permit additional one- or two-bit XORs. For distance at least d≥1 the sharp total is
```
m + ceil(m(d−1)/2)   when d ≤ m,
ceil((m+1)d/2)       when d ≥ m.
```
In the first regime no XOR is repeated. In the second regime repetitions are allowed and necessary when d>m. This covers any mixture of t wrong replies and e flagged erasures with d=2t+e+1 for full reconstruction; it also prices the fixed linear test for any predicate with an odd number of accepting inputs by the translation argument in the fixed-edge source. It does not price an adaptive or specially promised test.

## Grounded graph, two lower bounds

Use one vertex per bit and a ground. The compulsory direct reads are the m-edge star; all report differences are cuts. Every free vertex needs d−1 added incidences, while each added read supplies at most two. This gives the first lower bound. Degrees of all m+1 vertices, including ground (the flip of every free bit), must total at least (m+1)d, which gives the second. The larger bound switches at d=m, where they agree.

A simple graph on v vertices with e edges always has a realization with degrees differing by at most one. Take a realization minimizing the sum of squared degrees; if two degrees differ by at least two, some neighbor of the higher-degree vertex is neither the lower vertex nor adjacent to it. Moving that edge reduces the squares. This proof gives a constructive finite balancing operation.

## Sparse regime: no repeats

Keep the star; on its m leaves add a balanced simple graph with ceil(m(d−1)/2) edges, so every leaf has at least d−1 neighbors among the leaves. For a cut avoiding ground with s leaves, the star yields s reads. If s≥d that is enough. Otherwise the added cut contributes at least s(d−1)−s(s−1), by simplicity. The combined lower bound s(d+1−s) is at least d throughout 1≤s≤d. This construction also handles d=1 (only the star).

## Dense regime: complete layers

Write d=k m+r, 0≤r<m, k≥1, and N=m+1. Take k copies of the complete graph on N, which includes the required star, and a balanced simple residual graph with ceil(Nr/2) edges. A singleton cut has size at least km+r. For a cut with both sides of size ≥2 (only possible when N≥4), the complete layers give at least km+k(N−3). This already suffices for r≤N−3. The only remaining case is r=N−2: the residual graph has minimum degree at least N−2 and is connected (two components would each have at least N−1 vertices), hence supplies at least one more crossing edge. The edge total is exactly ceil(Nd/2).

If reads must be distinct, the ground has degree at most m; no d>m can be reached. At m=6,d=4 the exact systematic two-local total is 15: one may take the six leaf-cycle edges plus their antipodal matching and the compulsory star. At m=6,d=5 it rises to 18. The cost can differ from a non-systematic code or from three-local checks.

## Exact replay (Node.js)

Generate each graph by balancing a lexicographic edge list, then compute the smallest cut exhaustively.
```js
function balanced(n,e){
 const a=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n&&e;j++,e--){a[i][j]=a[j][i]=1;d[i]++;d[j]++}
 while(1){
  let u=d.indexOf(Math.max(...d)),v=d.indexOf(Math.min(...d));
  if(d[u]-d[v]<2)return a;
  const w=a[u].findIndex((z,i)=>z&&i!==v&&!a[v][i]);
  if(w<0)throw Error("exchange");
  a[u][w]=a[w][u]=0;a[v][w]=a[w][v]=1;d[u]--;d[v]++;
 }
}
let cases=0;
for(let m=1;m<=9;m++)for(let d=1;d<=4*m;d++){
 const N=m+1,k=d>=m?Math.floor(d/m):0,r=d-k*m;
 const a=k?balanced(N,Math.ceil(N*r/2)):balanced(m,Math.ceil(m*(d-1)/2));
 const mult=(i,j)=>k?k+a[i][j]:j===m?1:a[i][j];
 let e=0,dm=Infinity;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)e+=mult(i,j);
 for(let s=1;s<(1<<m);s++){let w=0;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(((s>>i)^(s>>j))&1)w+=mult(i,j);dm=Math.min(dm,w)}
 if(dm<d||e!==Math.max(m+Math.ceil(m*(d-1)/2),Math.ceil(N*d/2)))throw Error([m,d,dm,e]);
 cases++;
}
if(cases!==180)throw Error(cases);
```
