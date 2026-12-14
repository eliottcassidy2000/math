# Exact compact-lift scores on connected triangle cacti, and the bounded-mark frontier

Two complementary exact results for unit fiber resizing, **not** for the unrestricted Erdős #600 gap.

1. The [packed star-forest W[1]-hardness](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) persists parsimoniously with no new fiber size when the cap-one **base is a connected triangle cactus of diameter at most six**. The eligible graph is still the same star forest. This uses the same k+2 physical sizes, or ceil(k/b)+2 for fixed b. In particular width two, small diameter, and connectedness of the full base together do not turn the alphabet exponent into a parameter-only prefactor.
2. Exact-score **decision and witness recovery** are fixed-parameter tractable in the number of distinct original **weighted-degree marks**, the size of a supplied eligible modulator, and the maximum size of a residual eligible component. This is not claimed for counting or uniform sampling. On a star forest, in particular, bounded degree of eligible vertices **in the full base**, plus bounded fiber alphabet, suffices. Bounding only eligible degree is a different hypothesis.

## Connecting the physical reduction without spending an alphabet value

Use [Gauss’s carry-free color bundles](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) and the [independent isolated balance reservoir](https://github.com/eliottcassidy2000/each-problem/blob/5c73eb44c02545dcaafc85685864b9a8fa790c53/erdos-600/exact-score-alphabet-isolated-balance-reservoir.md). Thus there are d registers Σ a_ij x_j=T_i, ordinary leaves of sizes B^i−1, one common movable center size B^(d+1), and size-one private pages. A is the total ordinary leaf count, Q is the forced sum of candidate-center signs, and R=A+Q balance sites of the common center size were isolated. The packing reduction can treat a trivial constraint-free center like a balance site if needed; in the clique instance every candidate column has a nonzero incidence or selection entry. The trivial fixed NO case can use a size-one triangle with a nonzero target.

Give each old balance site its own triangle with two new size-one vertices. For every resulting component choose one size-one anchor: an ordinary private page in a star, or one fresh triangle neighbor in a balance component. Add a size-one hub, and for each anchor attach a separate triangle on the anchor, hub, and a new size-one page. This never connects two eligible vertices. The triangle blocks meet only at articulation vertices; no new interblock triangle appears. Every vertex is at distance at most three from the hub, including any unchosen private page. So the full base is connected of diameter at most six, is a triangle cactus (hence has treewidth two), and is cap one.

The only changed weighted degrees at eligible vertices are +2 at each balance site. Thus the added score is precisely 2 times their sign sum. This is a low digit, bounded absolutely by 2R; choose the existing physical radix larger if necessary, keeping the same count of sizes. The top digit still forces all ordinary leaves to +1 and the middle digits still force the packed register equations. Balance then forces every one of the R signs to −1, just as before. Subtract 2R from the target. The low digit now holds automatically, and every clique still has exactly one physical move. In the expanded lift each surviving base edge between two fibers sees just the third triangle's fiber; under a unit resize that count is positive and exceeds its old value by at most one. Consequently the ordinary elementary block construction still realizes actual cap-one-base compact lifts, without relying on arbitrary abstract degree marks.

## Decision by grouping actual marked components

Let M be the movable set; labels x_v belong to {−1,0,1} on M, and are zero elsewhere. For cap-one-base lifts the gain and balance constraints are
```
gain = Σ_(v∈M) w(v)x_v + Σ_(uv∈E[M]) x_u x_v,  balance = Σ_(v∈M)x_v = 0,
w(v) = Σ_(u∈N(v)) original_size(u).
```
Let r be the number of distinct integers w(v), given by the actual computed marks. Suppose deletion of a supplied set C⊂M of size q leaves every component of G[M−C] on at most h vertices. Enumerate the 3^q signs on C. Store their exact internal gain and balance as constants. Each other site's effective mark becomes w(v)+Σ_(u∈C∩N(v))x_u, so there are at most r(2q+1) different effective marks. Group residual components by marked graph isomorphism, preserving these marks. A simple all-permutations canonicalizer already costs only a parameter function per component. The number of types depends only on r,q,h, independently of both n and mark bit length.

Enumerate every ternary sign word on a representative of each type τ, recording its internal score g and net balance b. For each type/word use a nonnegative integer variable recording how many real components receive that word. For each type the variables sum to its multiplicity; add the two equations specifying required remaining exact score and balance. This ILP has at most
```
3^h Σ_(j=1..h) 2^binom(j,2) [r(2q+1)]^j
```
variables, and polynomial input bit length. [Lenstra's fixed-dimension integer programming algorithm](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf) therefore gives a parameter-only factor times a fixed polynomial in input length. A feasible solution lifts by assigning its prescribed word counts to the actual components through the chosen canonical identifications. If every signed assignment is disallowed by the equations, all these ILPs are infeasible. Empty movable or residual sets just use the corresponding zero sums.

For eligible stars with full-base degree at most Δ and t physical sizes, take C empty, h≤Δ+1, and r≤binom(t+Δ,t): a mark is determined by t nonnegative neighbor multiplicities summing to at most Δ. The count of profiles, not the magnitude of their scores, limits the number of ILP variables. This strengthens the **decision** exponent in the bounded-degree corner of [Euler's register decoder](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md), while leaving its exact counting and uniform sampling guarantees distinct. For counting one would have to weight every feasible multiplicity vector by multinomials, not just count the ILP solutions; fixed dimension does not supply that claim here.

## Physical replay and provenance

The following exact run checks the connector on two candidate signs constrained by x₁+x₂=0. It builds the 17-vertex, 24-edge triangle cactus explicitly, tests every old edge's unique page, and computes physical gains directly from products of lifted sizes for every sign word. It returns exactly three moves, with the two leaves fixed positive and two connected balance sites fixed negative. The general reductions are analytic; the ILP algorithm is not simulated by this small replay.

```javascript

const B=1000n, s=[], E=[], triangles=[];
const add=h=>(s.push(h),s.length-1);
const tri=(x,y,z)=>{triangles.push([x,y,z]);E.push([x,y],[x,z],[y,z]);};
const centers=[],leaves=[],bal=[],anchors=[];
for(let j=0;j<2;j++){
 const x=add(B**2n), l=add(B-1n), p=add(1n);
 centers.push(x);leaves.push(l);anchors.push(p);tri(x,l,p);
}
for(let j=0;j<2;j++){
 const x=add(B**2n),p=add(1n),q=add(1n);
 bal.push(x);anchors.push(p);tri(x,p,q);
}
const hub=add(1n);
for(const a of anchors)tri(a,hub,add(1n));
const adj=s.map(()=>new Set());
for(const [x,y] of E){adj[x].add(y);adj[y].add(x);}
for(const [x,y] of E)if([...adj[x]].filter(z=>adj[y].has(z)).length!==1)throw Error("not cap-one");
const distance=s.map(()=>Infinity);distance[hub]=0;const fifo=[hub];
for(let i=0;i<fifo.length;i++)for(const y of adj[fifo[i]])if(distance[y]===Infinity){distance[y]=distance[fifo[i]]+1;fifo.push(y);}
if(distance.some(x=>x>3))throw Error("diameter certificate");
const elig=[...centers,...leaves,...bal],goal=2n*B**2n-2n,sol=[];
for(let j=0;j<3**elig.length;j++){
 const x=s.map(()=>0n);for(let i=0;i<elig.length;i++)x[elig[i]]=BigInt(Math.floor(j/3**i)%3-1);
 if(x.reduce((a,b)=>a+b,0n)!==0n)continue;
 const gain=E.reduce((z,[a,b])=>z+(s[a]+x[a])*(s[b]+x[b])-s[a]*s[b],0n);
 if(gain===goal)sol.push(elig.map(i=>Number(x[i])));
}
if(String(sol)!=="1,-1,1,1,-1,-1,0,0,1,1,-1,-1,-1,1,1,1,-1,-1")throw Error(JSON.stringify(sol));
console.log({base:s.length,edges:E.length,solutions:sol});
```

The [fixed-fiber atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguishes data paid at the final score from local interface data. Three underused transfer tests:
- [March isolated-position cancellation](https://github.com/eliottcassidy2000/math/commit/5888ce911e3b65b69bdda3eafb140b7f8af2137c): an isolated variable factors from the rest of a statistic. Here the sites remain isolated in the *eligible* graph even after physical connection, so only one controlled linear low-digit charge appears.
- [July predecessor-carry atlas](https://github.com/eliottcassidy2000/math/blob/c2202f0d538caea9a9fe25bd8aaa8192e7ca54af/01-canon/theorems/THM-2640-predecessor-carry-private-root-atlas-and-target-action-clutching-no-go.md): keep a carry as a real register until the local discrepancy is bounded. Here the connection is absorbed by the low-order bound and never changes a higher register. This is not a transfer of the archived dynamical target.
- [October Syracuse section audit](https://github.com/eliottcassidy2000/math/blob/6504dfcf9f85d16f573badb5422c14cad210a1e9/05-knowledge/results/syracuse_transfer_finite_section_20261027.md): distinct marked classes with multiplicities are the correct data to aggregate. Here a class is a small graph with exact effective marks, and dropping those marks before grouping would destroy feasibility.

The unbounded-degree star constructions and the bounded-profile decision theorem give a narrow boundary. The remaining concrete question is what happens if the number of physical sizes and the **eligible** degree are bounded but degree into the size-one part, and thus the number of marks, is unbounded.
