# The H=9 neutral cubical level: a subdivided S5 Cayley graph, not a permutohedron

2026-12-25. Continuation of the [H=5 truncated-octahedral theorem](https://github.com/eliottcassidy2000/each-problem/commit/367fe00c9c1681f174c2c724eab21fb7fd713735) and the older [neutral SCC graph theorem](https://github.com/eliottcassidy2000/math/blob/b4673e68cc5a9a25a6233ff8f6b9e56003f5eb14/05-knowledge/results/changing_core_returns_20261113/geometry/NEUTRAL_SCC.md).

## 1. All possible strong cores

Use the exact odd directed-cycle packing formula H=1+2 alpha_1+4 alpha_2+..., and the product of H over ordered strongly connected components. Every nontrivial strong tournament on n vertices has at least n-2 directed triangles. To see this, start with a directed triangle S. If an outside vertex is mixed to S, strong connectivity of S yields an arc from its outneighbour class to its inneighbour class, hence a triangle with two S vertices; add that vertex to the strong set. Otherwise all outside vertices dominate or are dominated by S, and strong connectivity forces an edge from the dominated shore to the dominating shore. Add its two endpoints; each old vertex of S then gives a new triangle, so at least two new triangles have been paid. Continue until the full board is reached.

A strong tournament contains a cycle of every length from 3 to n: given a k-cycle, a mixed outside vertex can be inserted at a transition from an in-neighbour to an out-neighbour along the cycle; if no such mixed vertex exists, choose an arc from the dominated shore to the dominating shore and use a path of k-1 consecutive vertices of the old cycle plus those two outside vertices. In particular for n>=6 there are at least four triangles AND a directed 5-cycle, so H>=11.

H=3 strong components must be cyclic triangles. H=9 strong components must have order five (order four has only the strong H=5 type). On five vertices the condition is exactly three directed triangles and one directed 5-cycle: disjoint odd cycles cannot fit. The two isomorphism types, both rigid, have lex-pair masks 8 and 10 with 1 meaning smaller->larger. This is certified by exhaustive subset-DP over the 1024 five-vertex masks, and by displaying both 120-element orbits. Their outgoing row masks and triangles are:
```
8:  [16,1,3,7,14]   triangles 014,024,034
10: [20,1,2,7,14]   triangles 012,014,034
```
Hence every H=9 tournament is either a single five-site strong core of these types plus singleton shores, OR two ordered strong triangle cores plus singleton shores. In particular, the former is the first strong core level after H=5 (H=7 impossible for strong n>=5 by the triangle+5-cycle argument, and strong n<=4 already classified).

## 2. Exact neutral graph on the five-site core

Let Y denote the graph of all 240 labelled strong H=9 cores, with edges given by one literal arc flip. The two orbit types have degrees four (mask 8) and two (mask 10). At mask 8 its neighbors are 10,24,136,264. The direct degree-four neighbors 24 and 136 are obtained by relabelings s=(1 2), t=(2 3) on labels 0..4. The degree-two vertex 10 joins 8 to 14, and 264 joins 8 to 328. The relabelings taking 8 to 14 and 328 are r=(0 1 2 3 4) and r^-1 respectively.

Thus Y is precisely the Cayley graph of S5 with generators {s,t,r,r^-1}, with **all r-edges subdivided once**. The 120 high vertices are labeled by g in S5; direct moves are right multiplication by s,t, while a two-edge move traverses the subdivided r-edge. Every low vertex is used once by the equivariant construction. The generators generate S5 (conjugates of s by r yield adjacent transpositions). Therefore Y is connected. Its direct s,t subgraph is twenty disjoint hexagons (cosets of S3), and its r subgraph consists of twenty-four subdivided pentagons (decagons). These are specific subgraphs, not an exhaustive cycle basis.

The core has no squares: enumerate every candidate cube square by checking all four literal masks. Its entire cubical face polynomial is 240+360z. It is a one-dimensional connected graph, homotopy type a bouquet of 121 circles, and not a permutohedron (even its vertex degrees differ). All ordered-pair distance checks give graph diameter 12 and 31,440 of 57,600 ordered pairs not isometric to their Hamming distance. In particular the H=5 isometric geometry already fails at H=9.

Full converse is a free graph involution (Hamming distance ten moves every vertex; no edge fixed setwise). It preserves the connected core; quotient has 120 vertices, 180 edges, fundamental group free of rank 61. The index-two relation 121=2*61-1 checks the quotient.

## 3. All-order neutral cubical geometry

Use the cited neutral SCC theorem: a neutral flip cannot alter strong SCC decomposition or its order except swapping consecutive singleton SCCs. No triangle-core arc is neutral. Higher cubes split in the disjoint coordinate sets fixed by the block decomposition.

Put X_a for the transitive-tournament cubical complex on a named a-set, with face polynomial F_a(z), and A(u,z)=1/(1-u-zu^2/2)=sum F_a(z)u^a/a!.

**Type A:** choose the five-site core labels and split remaining labels into left and right shores, sizes l,r. There are binom(n,5)2^(n-5) connected components. Each is Y x X_l x X_r, with 240 l! r! vertices. Its fundamental group is F_121 x pi1(X_l) x pi1(X_r).

**Type B:** choose two ordered disjoint triples C1,C2, choose one of the two cyclic orientations independently in each, and assign the remaining n-6 labels to the three singleton shores L,M,R. There are 4 binom(n,3)binom(n-3,3)3^(n-6) components. Each is X_l x X_m x X_r with l!m!r! vertices. Each chosen core orientation persists on its component; only singleton shores move.

Summing all faces, omitting B if n<6:
```
binom(n,5) (240+360z) (n-5)! [u^(n-5)] A(u,z)^2
 + 4 binom(n,3)binom(n-3,3)(n-6)! [u^(n-6)] A(u,z)^3.
```
At z=0 this is 2 n!(n-4) + (n!/9) binom(n-4,2) for n>=6; at n=5 it is 240. Converse swaps left and right shores, and in type B swaps the ordered core pair, so every component except the literal n=5 core is paired with a distinct component. The quotient has half as many components, each with original topology. H=9 is thus the first level combining a non-permutohedral strong chamber and a completely different two-core product chamber.

## Exact replay of the only finite core computations (JavaScript)

```js
const n=5,edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
const N=1<<edges.length,full=(1<<n)-1;
function rows(m){let R=Array(n).fill(0);edges.forEach(([i,j],k)=>{if(m>>k&1)R[i]|=1<<j;else R[j]|=1<<i});return R}
function paths(R){let dp=new Int32Array((1<<n)*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let S=1;S<=full;S++)for(let i=0;i<n;i++)if(dp[S*n+i])for(let j=0;j<n;j++)if((R[i]>>j&1)&&!(S>>j&1))dp[(S|1<<j)*n+j]+=dp[S*n+i];return Array.from(dp.slice(full*n)).reduce((a,b)=>a+b,0)}
function strong(R){let S=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(S>>i&1)S|=R[i];if(S!==full)return false;S=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(R[i]&S)S|=1<<i;return S===full}
let hits=[];for(let m=0;m<N;m++){let R=rows(m);if(strong(R)&&paths(R)===9)hits.push(m)}
let S=new Set(hits),nb=new Map(hits.map(x=>[x,edges.map((_,i)=>x^(1<<i)).filter(y=>S.has(y))]));
let P=[];function gen(a,L){if(!L.length){P.push(a);return}for(let i=0;i<L.length;i++)gen(a.concat(L[i]),L.filter((_,j)=>i!==j))}gen([],Array.from({length:n},(_,i)=>i));
let ix=Array.from({length:n},()=>Array(n));edges.forEach(([i,j],k)=>ix[i][j]=ix[j][i]=k);
function map(m,p){let z=0;edges.forEach(([i,j],k)=>{let a=p[i],b=p[j];if(Boolean((m>>k)&1)===(a<b))z|=1<<ix[a][b]});return z}
let H=new Map(P.map(p=>[map(8,p),p])),L=new Set(P.map(p=>map(10,p)));
if(H.size!==120||L.size!==120||hits.length!==240||[...H.keys()].some(x=>L.has(x)||!S.has(x))||[...L].some(x=>!S.has(x)))throw Error('orbit');
if(hits.some(x=>nb.get(x).length!==(H.has(x)?4:2)))throw Error('degree');
console.log(nb.get(8).map(x=>({x,other:nb.get(x).filter(y=>y!==8),perm:H.get(x)})));
let squares=0,dia=0,bad=0;for(let x of hits){
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(x>>i&1)&&!(x>>j&1)&&S.has(x|1<<i)&&S.has(x|1<<j)&&S.has(x|1<<i|1<<j))squares++;
 let D=new Map([[x,0]]),q=[x];for(let i=0;i<q.length;i++)for(let y of nb.get(q[i]))if(!D.has(y)){D.set(y,D.get(q[i])+1);q.push(y)}
 if(D.size!==240)throw Error('connectivity');
 for(let y of hits){dia=Math.max(dia,D.get(y));if(D.get(y)!==(x^y).toString(2).replace(/0/g,'').length)bad++;}
}
if(squares||dia!==12||bad!==31440)throw Error('geometry');
```

## Connections

- [24-cell versus permutohedron](https://github.com/eliottcassidy2000/math/blob/b4673e68cc5a9a25a6233ff8f6b9e56003f5eb14/05-knowledge/results/cell24_permutohedron_s179.out): the previous 24-vertex factor really was permutohedral, whereas the 240-vertex factor is a subdivided named Cayley carrier.
- [Zeckendorf active seams](https://github.com/eliottcassidy2000/math/blob/b4673e68cc5a9a25a6233ff8f6b9e56003f5eb14/05-knowledge/results/zeckendorf_aliquot_permutohedron7_20261130/README.md): splitting an r-edge retains a physical intermediate state, in contrast to quotienting it away.
- [Neutral SCC factors](https://github.com/eliottcassidy2000/math/blob/b4673e68cc5a9a25a6233ff8f6b9e56003f5eb14/05-knowledge/results/changing_core_returns_20261113/geometry/NEUTRAL_SCC.md): the product factor theorem turns a 1024-mask core computation into an all-order result.

This is the complete H=9 level classification and cubical topology, not a universal Chan-Pak theorem.
