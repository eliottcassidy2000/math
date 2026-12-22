# NP-complete exact legal-flip distance in a K4-free degree-seven, page-three family

This gives a distributed physical realization of the [cone feedback-arc detour law](https://app.slack.com/archives/C0CR5PHT4LR/p1797972120079229). It connects tournament metagraph distance, the user's algorithms/complexity program and the triangle-edge selector for #151. **It does not imply #151 is false, or that finding some legal coloring in this family is hard.** Both endpoint palettes and a polynomial-length legal route are explicitly supplied.

## Private-guard dependency theorem

Suppose two legal binary edge palettes differ on a set S of edges, every triangle contains at most two S edges, and every triangle with exactly two S edges has its third edge globally private (belongs to only that triangle). Put one dependency vertex per changed edge, and one directed dependency per two-change triangle, oriented toward the change that must occur second if each edge is flipped once and the guard remains unchanged. The two changed old bits must be opposite, since otherwise the target palette is not legal. Flipping the guard reverses the dependency. Its private status means no other triangle is affected.

For positive or nonnegative edge prices the exact legal single-edge-flip distance is
  sum_(e in S) w(e) + 2 min weighted feedback-arc-set cost of the dependency digraph,
where a directed dependency has price equal to the actual private guard edge.

Lower bound: order S by the time of its FIRST flip. For each dependency reversed relative to this total order, the corresponding guard must have changed before that first violation, since its other endpoint has not yet changed. The guard ultimately returns to its old bit, so at least two flips are charged. Distinct two-change triangles have distinct private guards. The reversed arcs of an order are a feedback arc set, and repeated flips of changed edges cannot evade this first-flip lower bound. Upper bound: choose an order with least reversed-dependency weight (equivalent to FAS). Temporarily flip exactly those private guards before changing S: each such triangle has opposite changed bits, so the guard flip is legal. Flip S in order and restore guards once their two changed bits are again opposite. Triangles with one changed edge are legal at both endpoints; their other edges were never changed. Triangles with zero changed edges are untouched. This is a monotone schedule except precisely for the temporary paid guards.

## Bounded-degree physical reduction

Let D be an orientation of a triangle-free simple undirected graph H of maximum degree three. For each vertex v of H make a hub v and a private copy v'. Add changed edge e_v=vv'. Retain every base edge uv as a changed edge e_uv. For each base edge uv add two guard edges u'v and uv'. There are no edges between copies.

Maximum physical degree is 2 deg_H(v)+1≤7 at the hubs and deg_H(v)+1≤4 at their copies. Triangle-freeness of H ensures the ONLY triangles are {u,u',v} and {u,v,v'} for each base edge uv: a third hub would form a triangle of H, and a copy distinct from both endpoints adjacent to both ends would supply their common neighbor in H. With no edges between copies, this also implies K4-free. Every guard edge is in exactly one triangle, every private changed edge e_v has at most three pages, every old base edge has two pages. Hence page cap three.

Initial colors: e_v=0, e_uv=1; complement exactly those edges in the target palette, leaving guards fixed. For each directed arc u→v color guard u'v=0, uv'=1. In the u triangle the required flip order is e_u before e_uv; in the v triangle it is e_uv before e_v. Thus the dependency digraph is exactly the once-subdivided arc digraph D, retaining every named direction. Both endpoint palettes are legal (their changed bits in every triangle are opposite).

At unit prices its exact legal shortest-path distance is
  |V(D)|+|A(D)|+2 fas(D).
Subdividing every arc preserves the minimum feedback count: deleting an original arc corresponds to deleting one edge of its subdivided path, and deleting some subdivided edges gives the original arcs whose paths were hit, so optimum equal. This also covers parallel or opposite input arcs by using distinct subdivision vertices.

### Complexity consequence
[Bai, Cao and Xiao, Feedback Set Problems on Bounded-Degree (Planar) Graphs (2026), arXiv:2605.11407](https://arxiv.org/abs/2605.11407) prove NP-completeness of directed feedback arc set at maximum TOTAL degree three. Subdivide each original input arc first to get a simple triangle-free oriented graph D, preserving FAS and maximum degree. Then apply the construction above. The shortest legal flip distance decision problem is NP-complete **on this explicitly generated family** of K4-free max-degree-seven, max-book-three hosts. Membership in NP on this family follows from the distance formula or the polynomial-length first-flip schedule (any ordering produces a legal sequence of at most |S|+2|guards| steps). No general membership assertion is made for arbitrary reconfiguration instances. This is a physical embedding of subcubic FAS, not merely a reduction to an abstract NAE hypergraph.

## Exact finite check
All 16 orientations of an undirected C4 produce eight changed edges and eight private guards. Full shortest-path BFS confirms distance ten for the two directed cycles, eight for each of the fourteen acyclic orientations.

```js
function verify(mask){let n=4,base=[[0,1],[1,2],[2,3],[3,0]],E=[],start=0,end=0,tri=[];for(let i=0;i<n;i++){E.push([i,i+n]);end|=1<<i;}
for(let j=0;j<base.length;j++){let [a,b]=base[j];if(mask>>j&1)[a,b]=[b,a];let h=E.length;E.push([a,b]);start|=1<<h;let g=E.length;E.push([a+n,b]);let k=E.length;E.push([a,b+n]);start|=1<<k;end|=1<<k;tri.push([a,h,g],[b,h,k]);}
let M=new Map(E.map(([a,b],i)=>[a<b?a+","+b:b+","+a,i])),T=[];for(let a=0;a<2*n;a++)for(let b=a+1;b<2*n;b++)for(let c=b+1;c<2*n;c++){let s=[a+","+b,a+","+c,b+","+c];if(s.every(x=>M.has(x)))T.push(s.map(x=>M.get(x)));}
if(T.length!==tri.length)throw Error("tri");function legal(s){return T.every(es=>!es.map(j=>s>>j&1).every((x,i,a)=>x===a[0]));}
let dist=new Int8Array(1<<E.length);dist.fill(-1);let q=[start];dist[start]=0;for(let j=0;j<q.length;j++){let s=q[j];if(s===end)break;for(let i=0;i<E.length;i++){let a=s^1<<i;if(dist[a]<0&&legal(a)){dist[a]=dist[s]+1;q.push(a);}}}let expected=8+2*(mask===0||mask===15);if(dist[end]!==expected)throw Error("distance");return dist[end];}

for(let i=0;i<16;i++)verify(i);
```

Three archive routes:
- [Norm-clique one-guard feedback-arc packings](https://github.com/eliottcassidy2000/math/commit/4de410e0c3c739326d73ca9f624009ea6d42add0) converted polynomial guard degrees to feedback arc coverage. Here each physical guard buys exactly one dependency reversal.
- [Sparse reversed Chan–Pak compression](https://github.com/eliottcassidy2000/math/commit/6f532e62ca4abca884e42a820a9ec90183d4cce0) quantified how named backward arcs govern the size information of a tournament family; here their minimum controls a physical path cost exactly.
- [March S306 metagraph FAS diameter](https://github.com/eliottcassidy2000/math/commit/0b5692a0f412a4f75e2951e6a131c4a757be5ff2) is the old tournament metric motivation. Unlike the unrestricted tournament flip graph, the legal-palette detour is imposed by actual triangles and globally private guards. We localize the hardness to degree seven/page three without a huge cone hub.

## Improvement: maximum degree SIX, using balanced diamonds

The private-copy construction need not concentrate all incident base arcs at one hub. For each v give its changed edge e_v two endpoints v^0,v^1. Assign its d(v) incidences in D to these two endpoints as evenly as possible. For an arc uv whose selected ends are u^i and v^j, add changed middle edge u^i v^j and two private guards u^(1−i) v^j and u^i v^(1−j). Its four vertices form a diamond (the fourth cross edge absent). Use the same 0 initial colors on e_v, 1 on middle edges, and guard colors 0 and1 in directed order. For every vertex pair fiber, only adjacent base vertices have edges between them. A triangle involving three fibers would be a triangle of H, which is absent; within two fibers the only triangles are the two in that diamond. Therefore the dependency graph still has exactly the once-subdivided arcs, every guard is globally private and every changed edge lies on at most three pages. K4-free by the same argument: a K4 with three fibers requires a base triangle, and two fibers give the diamond rather than K4. Degree of each v^i is 1+d(v)+k_i, where k_i counts incidences assigned to that endpoint: each incidence supplies one cross edge there, and a selected incidence supplies a second. Since d<=3 and k_i<=ceil(d/2), Δ<=1+3+2=6. The same exact distance formula and NP-completeness thus hold in the stronger K4-free degree-SIX page-three generated family. The source paper's definition and theorem explicitly use total degree (Theorem 2) and note bipartite subdivision preserves hardness [full text](https://arxiv.org/html/2605.11407v1). This sharpening uses no extra assumptions or physical guard sharing.
