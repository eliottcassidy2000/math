# Sharp all-distance edge price for quantum root-gradient codes

## Definition and result
For a connected simple graph G with r>=2 distinct named roots, one prime-p qudit per edge, use the coherent gradient code of [the root-ownership construction](https://github.com/eliottcassidy2000/each-problem/commit/99d23d7dac7a4db6af7f85dcff8c3e7861c6bf64). It encodes r−1 logical qudits. Its distance is exactly
[
d(G,R)=\min\{\min_{x\ne y\in R}\mathrm{dist}_G(x,y),\ \min_{\emptyset\ne S\cap R\ne R}|\partial S|\}.
]
Here the second minimum ranges over vertex subsets separating at least two roots. It is the minimum edge cut separating roots, not necessarily the graph's ordinary minimum cut.

**Optimal resource theorem.** For every r>=2 and integer d>=2, the exact least number of physical edge qudits in this code family with distance >=d is
[
m(r,d)=\lceil r d^2/2\rceil.
]
In particular one arbitrary unknown physical error (distance 3) can be corrected on two logical qudits using 14 physical qudits (three roots), and 14 is sharp *within this family*. With r=2,d=3 the three parallel length-three paths give the 9-qudit repetition-in-two-bases analogue of the Shor code. This is not a lower bound for general quantum codes. No assertion of arithmetic edge-label realization is made.

## 1. Distance from exact erasure
The source's erasure criterion is b(E)=r and b(G−E)=1, where b counts components meeting the root set. The smallest bad E either connects two roots (a shortest path minimizes this) or disconnects roots in the complement (a minimum root-separating edge cut minimizes this). Hence the formula. The [Knill–Laflamme error criterion](https://arxiv.org/abs/quant-ph/9604034) identifies correction of all errors on up to t unknown sites with scalar action of every product of two such error operators on the code. Those products span the operators on up to 2t sites, so the erasure distance yields correction of floor((d−1)/2) arbitrary errors. The Choi recovery theorem in the source gives the same criterion for the flagged erasures. These are ideal quantum storage errors, not circuit-level fault tolerance.

## 2. Sharp lower bound: distance balls must pay for root cuts
Let B_i(x) be the distance-i ball around root x. If d=2s, each of the s cuts partial B_i(x), 0<=i<s, has >=d edges because it separates roots. The cuts are disjoint for distinct levels of one root, since adjacent sites' distances differ by at most one. For two distinct roots, no edge can appear in cuts at i,j with i+j+1<d: its endpoints would give a root-root path of that length or less. Thus all rs such cuts are edge-disjoint: m>=rsd=rd^2/2.

If d=2s+1, count the same disjoint rs internal cuts. Add the r cuts of B_s(x): these balls are vertex-disjoint and their boundary edges are disjoint from the earlier cut edges (i+s+1<=2s<d). Each new edge is counted at most twice. Thus m>=rsd+ceil(rd/2)=ceil(rd^2/2). Root cuts must be paid even if other vertices are permitted to have degree one.

## 3. Construction when rd is even
If d is even, take a cycle on the r roots, each edge with d/2 parallel copies. At r=2 interpret the cycle as a digon with d parallel edges in total. Every nontrivial root cut has at least d edges. If d=2s+1 is odd and r is even, use s copies of each cycle edge and a perfect antipodal matching (r=2 use d parallel edges). Every cut with at least four cycle crossings has >=4s>d; a contiguous interval with exactly two crossings has at least one crossing matching edge, and in fact at least two unless one side is a singleton. Thus the base multigraph is d-regular and d-edge-connected. For d odd and r>=4, its only minimum cuts isolate one vertex.

Replace each base edge by a private length-d path. The resulting physical graph is simple for d>=2. Minimum root distance is d and root cut size is d. Number of edges = d*(rd/2). This construction simultaneously attains the two independent root budgets.

## 4. Construction in the odd-odd case
Let r>=3 and d=2s+1>=3 both be odd. Start with the preceding odd-distance multigraph on r+1 roots. Contract two adjacent vertices of its cycle, removing the s internal edges. The result has r roots; the contracted root x has degree d+1, all others degree d, and every root cut still has >=d edges. A cut of size exactly d isolates one *uncontracted* vertex, because its lift to the original graph cannot separate the two contracted vertices. Choose two x-incident edges to distinct other roots a,b (always exists, including r=3).

Subdivide all multiedges into length-d paths, except replace those two chosen paths by one shared length-s prefix x->h and two private length-(d-s) arms h->a and h->b. This saves exactly s edges:
d*(rd+1)/2-s=(rd^2+1)/2.
Every root pair remains at distance >=d: x-to-arm endpoints has length d and a-to-b through the fork has length 2(d-s)=d+1. All other paths between successive roots have length d.

For root cuts, contract all degree-two internal chains in the cut calculation. With root partition fixed, the old two chosen links cost 0,1,2 according to the count crossing the partition. The fork costs 0,1,1 (optimizing which side contains h). Hence the cut price can drop by at most one; it drops only if both selected links cross. An old minimum cut isolates an uncontracted root, so cannot cross both links to distinct endpoints. Consequently every new root cut still costs >=d. This completes the matching lower and upper bounds for every parity.

The r=3,d=3 graph has 12 vertices including the three roots, 14 edges, two logical qudits, and distance three. It can be viewed as a subdivided double-double-single triangle, with one of the degree-four root's two links to distinct neighboring roots sharing its first edge.

## 5. Exact replay
Constructed and checked all 48 cases 2<=r<=9, 2<=d<=7. BFS computes every root pair distance; integral augmenting-path max-flow computes every pair cut. Each case attains the exact edge price and both minima equal d. The argument above proves all sizes.

```js
function build(r,d){let odd=(r*d)%2===1,n=r+Number(odd),core=[];const s=Math.floor(d/2);for(let i=0;i<n;i++)for(let j=0;j<s;j++)core.push([i,(i+1)%n]);if(d%2)for(let i=0;i<n/2;i++)core.push([i,i+n/2]);if(odd){core=core.map(([a,b])=>[a===n-1?0:a,b===n-1?0:b]).filter(([a,b])=>a!==b);}let M=r,E=[];function path(a,b,k){for(let i=1;i<k;i++){let z=M++;E.push([a,z]);a=z;}E.push([a,b]);}if(odd){let incident=core.map(([a,b],i)=>[a===0?b:b===0?a:-1,i]).filter(x=>x[0]>=0);let [a,i]=incident[0],[b,j]=incident.find(x=>x[0]!==a);let h=M++;path(0,h,s);path(h,a,d-s);path(h,b,d-s);core=core.filter((_,ix)=>ix!==i&&ix!==j);}for(let [a,b] of core)path(a,b,d);return {M,E};}
function verify(r,d){let {M,E}=build(r,d),A=Array.from({length:M},()=>[]);for(let [a,b] of E){A[a].push(b);A[b].push(a);}let dist=Infinity,cut=Infinity;for(let x=0;x<r;x++){let D=Array(M).fill(-1);D[x]=0;let Q=[x];for(let a of Q)for(let b of A[a])if(D[b]===-1){D[b]=D[a]+1;Q.push(b)}for(let y=x+1;y<r;y++){dist=Math.min(dist,D[y]);let cap=A.map(row=>new Map(row.map(b=>[b,1]))),flow=0;while(true){let par=Array(M).fill(-1);par[x]=x;let Q=[x];for(let a of Q){for(let [b,c] of cap[a])if(c&&par[b]<0){par[b]=a;Q.push(b)}if(par[y]>=0)break}if(par[y]<0)break;for(let b=y;b!==x;b=par[b]){let a=par[b];cap[a].set(b,cap[a].get(b)-1);cap[b].set(a,cap[b].get(a)+1)}flow++;}cut=Math.min(cut,flow);}}if(E.length!==Math.ceil(r*d*d/2)||dist!==d||cut!==d)throw Error(JSON.stringify({r,d,M,m:E.length,dist,cut}));return [r,d,M,E.length,dist,cut]}
for(let r=2;r<=9;r++)for(let d=2;d<=7;d++)console.log(verify(r,d));
```

## 6. Typed archive bridges
- [Root-gradient erasure and marked ownership](https://github.com/eliottcassidy2000/each-problem/commit/99d23d7dac7a4db6af7f85dcff8c3e7861c6bf64) supplies the exact two independent leak ranks. Complete comparison graphs fail the arbitrary-error test because roots are adjacent. The new carrier changes the graph, not just its edge labels.
- [Square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) separates a real arithmetic contact from an abstract graph subdivision. The optimal distance-three forks are abstract networks; square-sum embedding with all original physical labels and sharp height is a separate test.
- [Exact/noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) and [minimum-support three-design tariff](https://github.com/eliottcassidy2000/math/commit/8c44b7f55d751c3af4900377436ee3abb729e74a): a quantum cut budget and a scalar repeated-read budget are distinct dual resource laws. Here root distance and root edge-connectivity must both survive.
- [Signed spin-clock model](https://github.com/eliottcassidy2000/math/commit/b21ac137bd04695574f6c3253e88a603f8789e62): the direction shadow loses sign; the gradient code retains arbitrary coherent phases instead of merely a fixed directional state.
- Conversation exchange 7 (characters 46472–64791) read in full. Its conditional model combines parity-selected chord lengths with three exterior generators (D^4=0 but D^3≠0) and a spinorial eight-cycle versus directional four-cycle. The silver chord ratio is exact under equal octants, and the three-position preference depends on the chosen half-cycle and parity selector; it is not a derived empirical causal law. The present graph-code result is a distinct literal consequence of retaining complementary reads. It does not identify the exterior nilpotence operator with Bott's eta or prove an actual developmental interaction law.

Next: impose square-sum edge realization or a rooted planar graph constraint and determine which of these optimal carriers remain feasible; compare cyclic length-three repair with the 3–4–5 labeled path. No solution to an unrestricted tournament, Moore or Collatz conjecture is being claimed.
