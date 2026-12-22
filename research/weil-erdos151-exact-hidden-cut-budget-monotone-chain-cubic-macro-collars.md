# Exact hidden-cut budget under coupled physical collar gluing

2026-12-22. [Nemenyi's four-port unit-cost receiver](https://github.com/eliottcassidy2000/math/blob/69e391c64d59c676dd1035c0eb0f6412855e3917/research/nemenyi-erdos151-four-port-unit-cost-physical-two-auxiliary-sharp.md) requires exactly two hidden cut vertices. [Shannon's cubic macro-compiler](https://github.com/eliottcassidy2000/math/blob/b2d4b95f2305482d958517346170806a43e1fd45/research/shannon-erdos151-degree-nine-private-page-cubic-minor-compiler.md) shows that large high-page cores can remain cut-solvable. Here these two become one precise theorem: arbitrary connected bipartite subcubic macro graphs can couple arbitrarily many sharp four-port receivers **without permitting any reuse of the hidden vertices**, even with completely unrelated replacement cut graphs.

## Monotone-chain lower bound for auxiliary cut complexity

For a finite graph-representable Boolean table F, let a(F) be the minimum number of hidden binary vertices in any submodular quadratic cut representation, allowing arbitrary unary terms, constants and capacities. For x<=y coordinatewise write F|[x,y] for its restricted table. Then for every chain x_0<=...<=x_k,

    a(F) >= sum_i a(F|[x_(i-1),x_i]).

Proof: write F(x)=min_h E(x,h), where E is submodular jointly. For each x the set of minimizers in h is closed under meet/join, so has a unique inclusion-minimal element h(x). For x<=y, use submodularity with (x,h(x)),(y,h(y)). Their meet and join have port assignments x and y respectively. Their energies are each at least the corresponding optimum, so both are optimal, forcing h(x)<=h(y) by minimality at x. Thus every hidden bit changes monotonically, at most once over the chain. In an interval [x_(i-1),x_i], a hidden bit whose endpoint values agree can be fixed there: by monotonicity its value in this chosen minimal optimum is constant for every intermediate port word. This produces a representation of the restricted table using only those hidden bits that actually change between the endpoints. These sets of changing bits are pairwise disjoint over the chain. Sum their counts.

This gives a computable lower-bound certificate by weighting intervals with any proven local auxiliary lower bound and finding the heaviest monotone path in the Boolean lattice. Unlike a mere tensor product count it works where local tables are coupled by any interactions and the global representation has arbitrary hidden-to-hidden edges. For a direct sum the auxiliary count is exactly additive (upper bound concatenates representations and lower bound takes successive whole-block intervals). A useful stronger version: if a local lower-bound certificate is invariant under unary changes, then adding ANY submodular quadratic edges between different blocks leaves the same additive lower bound, since cross-block edges restrict to unaries on each whole-block interval. Unary terms never change a(F), as they can be added or subtracted in a cut representation. The direct-sum upper bound also remains available with the cross-block edges.

Finite table with infinite-capacity representation: replace infinite caps by sufficiently large finite caps to preserve every finite port-word optimum, or apply the argument directly on feasible subcubes. Only finite tables are needed below.

## Coupled actual #151 receiver family at physical degree nine

Let H be any connected simple bipartite graph of maximum degree three, r vertices and m edges. Give each macro vertex a disjoint copy of Nemenyi's seven-vertex collar: apex A_v; six spoke feet P_(v,1..6); rims 51,52,53,61,62,64. All old spoke colors are 000011, and old rim colors 011111. The first four spokes are the retained ports. For each macro edge uv choose a distinct unused port index i at u and j at v. Identify the two corresponding feet P_(u,i),P_(v,j) into one vertex, and add the private edge A_u A_v with initial color 1. The new triangle A_u,A_v,P has old colors 0,0,1, so it starts valid.

Because no port is used twice, no two original spoke edges become identical. The only cross-copy physical triangles are the intended macro-edge triangles: any triangle with two apices must use their unique shared foot, and no three apices form a triangle since H is bipartite. No other cross-copy edges exist except these apex edges and shared feet. Thus each new apex edge is private; original rim edges remain private; the entire host is K4-free. The physical maximum degree is <=9: each apex starts at degree six and gains at most three macro edges, and a merged port foot has degree at most six. Every old port spoke starts on <=2 pages and gains at most one; hidden spokes stay on three pages. New apex edges have one page. The host has

    vertices = 7r-m, edges = 12r+m, triangles = 6r+m.

Every cost is ONE. The initial coloring is entirely legal, and every final boundary word has a legal extension (all private edges can independently change).

Eliminate all rim and macro private edges. The exact cost is a sum of r original four-port tables F_v plus one penalty x_(u,i)x_(v,j) per macro edge. Complement all four ports and both gauged hidden coordinates in each block of one bipartite shore. This preserves its internal submodularity and changes each macro penalty to a directed off-diagonal cost x(1-y) or (1-x)y, so the joint cost is a cut function. Its port interaction support is connected: each original four-port interaction support is connected and each macro link contributes an actual nonzero mixed pair. In each block-restricted subcube the macro penalties are merely unaries. Nemenyi's two-hidden lower bound therefore still applies, including after whole-block complementation. The monotone-chain theorem requires >=2r globally, and the original two hidden sites per block attain exactly 2r. No alternate cut graph, regardless of cross-block auxiliary interactions, compresses this bank below half as many hidden vertices as retained ports.

The connected interaction graph also fixes the gauge up to global complement: a submodular mixed difference which is strictly negative somewhere cannot have exactly one endpoint complemented. A global complement preserves auxiliary complexity. Thus this lower bound remains true if the replacement is allowed to choose another submodular port gauge.

For H=K3,3 the actual physical host has 33 vertices, 81 edges, 45 triangles, max degree9/page cap3, 24 retained ports and exact hidden cost12. For H the cube these numbers are 44,108,60,9/3,32 and16. Bipartite cubic families have unbounded size, and one can choose H with unbounded treewidth: it is a minor of the connected port interaction graph by contracting each original four-port connected support. This is an exact resource cost even in a globally tractable physical high-page family; it says neither that a cut representation is hard to evaluate nor that every minimal #151 counterexample falls in this class.

## Structural replay

The following independent graph construction check covers 31 macro hosts (edge, 4-cycle, K3,3, cube, and 27 cyclic cubic bipartite graphs on 8..60 vertices). The largest has 330 vertices, 810 edges, 450 triangles; every asserted degree/page bound and initial coloring is exact.

```js
const local=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[5,1],[5,2],[5,3],[6,1],[6,2],[6,4]],
old=[0,0,0,0,1,1,0,1,1,1,1,1];
function check(r,links){
 let p=Array.from({length:7*r},(_,i)=>i),root=x=>p[x]===x?x:p[x]=root(p[x]);
 let slots=Array(r).fill(0);
 for(const [u,v] of links)p[root(7*v+1+slots[v]++)]=root(7*u+1+slots[u]++);
 let E=new Map();
 function edge(a,b,c){a=root(a);b=root(b);if(a>b)[a,b]=[b,a];let k=a+","+b;
   if(E.has(k))throw Error("duplicate");E.set(k,c)}
 for(let i=0;i<r;i++)local.forEach(([a,b],j)=>edge(7*i+a,7*i+b,old[j]));
 for(let [u,v]of links)edge(7*u,7*v,1);
 let V=[...new Set(p.map((_,i)=>root(i)))],adj=new Map(V.map(v=>[v,new Set()]));
 for(let k of E.keys()){let [a,b]=k.split(",").map(Number);adj.get(a).add(b);adj.get(b).add(a)}
 let pages=new Map([...E.keys()].map(k=>[k,0])),tri=0;
 for(let a of V)for(let b of adj.get(a))if(b>a)for(let c of adj.get(b))
 if(c>b&&adj.get(a).has(c)){
   tri++;let ks=[a+","+b,b+","+c,a+","+c],cs=ks.map(k=>E.get(k));
   if(cs.every(c=>c===cs[0]))throw Error("bad coloring");
   for(let k of ks)pages.set(k,pages.get(k)+1);
   for(let d of adj.get(a))if(d!==b&&d!==c&&adj.get(b).has(d)&&adj.get(c).has(d))throw Error("K4")
 }
 if(tri!==6*r+links.length||V.length!==7*r-links.length||E.size!==12*r+links.length||
 Math.max(...[...adj.values()].map(s=>s.size))>9||Math.max(...pages.values())>3)throw Error("wrong");
}
check(2,[[0,1]]);check(4,[[0,1],[1,2],[2,3],[3,0]]);
check(6,Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[i,3+j])).flat());
check(8,Array.from({length:8},(_,i)=>[1,2,4].map(k=>[i,i^k]).filter(([a,b])=>a<b)).flat());
for(let n=4;n<=30;n++)check(2*n,Array.from({length:n},(_,i)=>[0,1,2].map(j=>[i,n+(i+j)%n])).flat());
```

## Three archive connections

- [Blockwise Hall leakage articulation messages](https://github.com/eliottcassidy2000/math/commit/e06c2f5cea6c58ba3573a6d926489b1576e02c12): a separator's effect becomes a unary boundary price. In the new argument the cross-macro couplings become unaries on each Boolean chain interval, so exact local auxiliary lower bounds survive without separability of the full cost.
- [Pendant smoothing residue-chain thresholds](https://github.com/eliottcassidy2000/math/commit/f9510086b6cda99afb387685e8843b9dc0f73943): cumulative monotonicity lets one charge each threshold at its first crossing. The inclusion-minimal hidden optimum likewise has a one-time 0→1 crossing.
- [Gilbreath finite hidden-state chronological queue](https://github.com/eliottcassidy2000/math/commit/7e48ebea9bc1f4c05a6256f0d7ceaa6f9f1cdb54): expired labelled cohorts do not reenter even if visible window changes direction; here the canonical hidden transitions cannot recur along a monotone boundary chain, which supplies the additive lower certificate. This is not an actual-prime bound.

The uniform cut-compression warning is now quantitative: even a bipartite, globally cut-solvable family at the literal degree-nine cap and a legal all-unit palette may require a linear number of hidden vertices. It does not establish #151 itself.
