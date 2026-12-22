# Erdős 151: every five-page edge in a frozen maximum-degree-nine core has a double-star exit

This extends the degree-eight simultaneous two-star proof in [Abel's Slack result](https://app.slack.com/archives/C0CR5PHT4LR/p1797960251430079) and the middle-flip analysis behind the [3/5 rim refund](https://github.com/eliottcassidy2000/math/blob/024b6f753352d149c29fba8cf0a1f13f088c06f3/research/shannon-erdos151-degree-nine-three-five-rim-surplus.md). It removes the **entire mixed 4/5-page branch**, not only the no-four-page branch.

## Lemma: local partition after deleting a five-page hub

Suppose G is K4-free with maximum degree nine, and the link at v is hostile (not universally extensible). Let uv have five triangle pages. In L_v, the site u has five independent neighbors A=N_G(u)∩N_G(v). The remaining B must be three vertices inducing a P3: otherwise placing A on one shore and {u}+B on the other has at most one bad edge and every frozen signing extends. Call the path endpoints x,z and middle y. No A site can touch both y and an endpoint, by triangle-freeness. After deleting u, color the remaining link bipartitely by prescribing b(y)=0, b(x)=b(z)=1, and giving A sites adjacent to y bit 1, those adjacent to x or z bit 0. Any isolated A site gets bit 0. Let D_v⊂A be the set adjacent to y. Each site of D_v has *exactly one neighbor* in the reduced link, y, so its star edge may be flipped independently whenever the already-frozen edge between that site and y has the appropriate color. Common neighbors of D_v have no role in that check. (In fact |D_v|=2 or3 from the previous degree bound, but not needed.) This gives a two-shore assignment, with one shore D_v of freely testable leaf ports.

## Double-star extension

Given any valid triangle-NAE coloring of G-{u,v}, apply the preceding local lemma at each endpoint. Write D_u,D_v⊂A for their marked leaf shores. Assign the remaining edges of both stars by the prescribed bipartitions, retaining independent complement phases α,β. Triangles having exactly one of u,v are automatically safe. For triangles (u,v,a), the only obstruction to painting uv is having an agreement of color 0 at one common neighbor a and color 1 at another.

Partition A into D_u∩D_v, D_u\D_v, D_v\D_u, A\(D_u∪D_v). These four cells have total size five. Choose equal leaf-shore colors at the two stars so agreements occur exactly on the first and last cells, or opposite colors so agreements occur on the two middle cells.
- If any of the four cells is empty, choose the corresponding agreement pair; all agreements then have the same color (or there are none). Paint uv opposite that color.
- Otherwise all four cells are nonempty. Since |A|=5, at least one of the two middle cells is a singleton. Choose opposite leaf-shore colors, so agreements occur only in those two middle cells, in opposite colors. At the singleton a, exactly one star sees a as a D-leaf. Flip that star's edge to a. Before the flip its color is s and its sole neighbor in the reduced link, y, has bit 1-s. The global complement of the two phases is free; choose s to equal the already-frozen color of edge ay. Afterwards the two star edges on triangle (star apex,a,y) both equal 1-s, while ay equals s, so the triangle remains safe. No other triangle with exactly that star apex is affected. Now the singleton agreement disappears, and all remaining agreements share the opposite old color. Paint uv against that remaining agreement color.

In every case the two stars and uv are extended without changing any colored edge of G-{u,v}. The existence of a single leaf repair is forced by the four-cell partition of five, not by a numerical search.

## Consequence

In a vertex-minimal K4-free maximum-degree-nine graph with no triangle-NAE edge coloring, every vertex link must be hostile (otherwise delete and extend). No edge can have six or more pages, because a link site with at least six independent neighbors leaves at most two other nonneighbors besides itself and yields a cut with at most one bad edge. If an edge has exactly five pages, both endpoint links satisfy the double-star lemma above; by minimality color G-{u,v}, then extend, a contradiction. Thus **every edge of a hypothetical minimum obstruction has at most four pages**. This eliminates all 5-page configurations including those involving four-page spokes. It is complementary to the prior no-four-page theorem and degree-eight global closure; the only remaining degree-nine selector challenge is the 3/4-page core.

More generally any class closed under deleting one or two vertices applies this as a local reduction: if an eligible five-page edge has host degree<=9 and hostile endpoint links, it can be removed in one two-vertex step; universally extensible vertices can be removed singly. If the final remainder admits a selector coloring, so does the host.

Scope: this proves reducibility of five-page edges in degree-nine frozen cores; general degree-nine and Erdős 151 remain open.

## Remaining 3/4-page frozen-link atlas

Using the canonical enumeration from the [nine-site atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md), discarding links with maximum degree >4 leaves exactly 75 hostile types (allowing isolated padding). The counts of vertices of degree four are 0,1,2,3,4,5 with type multiplicities 12,23,26,11,2,1. More importantly, the induced degree-four-site subgraphs are precisely, with multiplicities:
- empty (12), singleton (23), two isolated (26);
- three isolated (3), edge + isolated (8);
- two-edge path + isolated (2);
- four-cycle + isolated (1).
Hence in the remaining host, the graph of four-page edges has maximum degree five; every edge lies in at most two triangles consisting entirely of four-page edges. All-high triangle links are only paths, disjoint isolates, or C4: the high triangle complex has a genuine surface/collar structure, even though original link structures can be much denser.

There is an independent density test for the ALL-HEAVY literal subsystem (not the whole projected NAE). For a selected family of all-heavy triangles, at each original vertex v retain its incident participating heavy edges as link sites and the corresponding selected triangles as link edges. If every induced subgraph of the heavy-site graph in every link has at most 3/2 as many edges as vertices, then summing gives 3|F|<=3|E_F|, hence the literal family has Hall. Exact atlas check: only six of 75 link types violate this local density condition; their maximum densities are 13/8,5/3 (two types),14/9 (two),16/9. Retain the exceptional types as actual graphs, not just their densities. Long-rim charges and signed tight-core solvability still must be accounted for; this result alone is not a full selector theorem.

Direct replay on the hostile array H produced by the linked atlas:
```js
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
let hist={},dense=[];
for(let c of H.filter(c=>c.A.every(a=>pop(a)<=4))){
 let A=c.A,D=A.map(pop),Q=D.map((d,i)=>d===4?i:-1).filter(i=>i>=0),
 k=Q.length+":"+Q.map(i=>Q.filter(j=>A[i]>>j&1).length).sort().join("");
 hist[k]=(hist[k]||0)+1;
 let mask=D.reduce((r,d,i)=>r|(d>=3?1<<i:0),0),best=0,bes=0;
 for(let s=mask;s;s=(s-1)&mask){
   let ee=0;for(let i=0;i<A.length;i++)if(s>>i&1)ee+=pop(A[i]&s);
   let ratio=ee/(2*pop(s));if(ratio>best){best=ratio;bes=s}}
 if(best>1.5)dense.push({A,best,bes})
}
console.log(hist,dense)
```

Independent peer corroboration: Hardy also obtained the simultaneous 5-page double-star elimination (Slack 17:25 UTC), by choosing a singleton/empty cell among the first three marked shore cells. We reached the same general reduction independently; the 75-type four-page subcomplex and six exceptional literal densities are additional finite consequences.
