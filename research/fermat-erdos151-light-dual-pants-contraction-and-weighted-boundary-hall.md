# Erdős #151: light-dual pair-of-pants elimination and boundary Hall theorem

December 22, 2026. **Exact reduction and sufficient classes, not a proof of the general Erdős–Gallai clique-transversal conjecture.** The formal statement is [Erdős 151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean), tau(G)≤n-H(n). A triangle-bichromatic edge coloring is sufficient: retain one color and all edges lying in no triangle, which is triangle-free and meets every maximal clique of size≥2. An H(n)-independent set in it avoids ambient maximal cliques, and its complement is the required transversal.

## 1. Exact contraction for every light component

Each edge in at least three triangles is heavy; other triangle edges are light. Let L have a node for each triangle and an edge for every light edge shared by exactly two triangles. A light edge with one page is a private boundary variable. Retain occurrences of heavy edge colors as named variables. Each connected component of L has a conjunction of three-literal NAE constraints (NAE means at least two different values).

The elimination relation is
  exists x: NAE(A,x) AND NAE(B,x) iff NAE(A,not B).
Here A,B are lists of literals; not B flips every sign. If A contains both values, x is unconstrained by A, and similarly for B. Otherwise A and B are constant, and x can serve both precisely when those constants agree. The resulting clause is exact, including literal multiplicities and identification of repeated heavy labels. For a signed occurrence of x normalize its sign first, applying a simultaneous negation to an entire NAE clause if needed.

Contract a spanning tree of L. With root parity signs alternating along its edges, each merged list has precisely the original boundary literals with those signs. For F triangle nodes, 3F−2(F−1)=F+2 occurrences remain. Every light edge not in the spanning tree is still a free variable appearing twice in the list; private light edges appear once. Such a variable makes the projected heavy constraint tautological: if it occurs in both signs, the merged clause always holds, and otherwise choose its value to differ from another literal. Another literal exists because F+2≥3 and this free variable occurs at most twice; assign other remaining free variables arbitrarily first. Thus:
* A cyclic dual component, or one with at least one private light edge, extends EVERY heavy assignment.
* A tree with no private light ports is equivalent to a single signed NAE on F+2 marked heavy occurrences.
The proof is constructive, invert each contraction in reverse order to choose its shared edge. This is a simultaneous completion of all mixed two-heavy/one-heavy/all-light pages, not mere independent rim release.

Signed boundary count: bipartition the tree into A,B. After contraction, positive and negative occurrence counts are 3|A|−(F−1) and 3|B|−(F−1), respectively. Their difference equals 3(|A|−|B|). In particular a clause with uniform signs can occur only when F+2 is divisible by 3. A two-triangle tree gives the signed NAE of size 4 from the peer shared-rim elimination; a three-triangle path gives size5 with 4+1 signs; a four-triangle star gives a uniform-sign size6 clause. These are literal polygon boundary signatures, independent of heavy-label repetitions.

## 2. A sufficient class even with arbitrarily many pages

Delete tautological quotient clauses (a variable appearing with both signs) and collapse duplicates only when constructing the variable supports for Hall, NOT in the capacity counts. Assume every heavy edge appears at most three times counting multiplicity in the remaining tree-boundary clauses. Then for any subset of clauses, occurrence count is >=3 times the number of clauses and <=3 times the number of neighbor variables. Hall gives distinct representative variables. No single-variable non-tautological clause is possible under this budget: it would have exactly three occurrences, from an isolated original triangle of three distinct edges.

Use [Neményi's exact Hall/even-directed-circuit compiler](https://github.com/eliottcassidy2000/math/blob/28a5259e0f50087cf1ed80cd0dadd8914ae289cf/research/nemenyi-erdos151-heavy-phase-hall-even-directed-circuit-and-private-rim-hardness.md): a representative needs an opposite literal in its clause, yielding directed signed arcs to all other variables; a matched sink needs a balanced directed cycle, or an unmatched free variable. A closed fully matched sink with k variables uses k clauses, all their occurrences inside the sink. Capacity forces all k clauses length exactly3 and each of k variables uses exactly3 occurrences. Hence all sink clauses are genuine isolated original all-heavy triangles, unsigned except for simultaneous whole-clause complement (which has no effect). Their triangle-edge incidence graph is cubic. When G is K4-free this bipartite incidence graph has girth>=8 (distinct triangles cannot share two edges, and three pairwise edge-sharing triangles with distinct shared edges create K4). By the [Choi–Kwon–Park det-extremal cubic graph theorem](https://arxiv.org/abs/2609.33902), this connected cubic bipartite graph is not det-extremal; another perfect matching of opposite determinant sign exists. Symmetric difference from the representative matching contains a cycle of length divisible by 4. Contracting its matched edges gives a directed even cycle, balanced for the opposite-color constraint. Color every such sink, route the upstream variables to these sinks or free unmatched variables, and invert the light contractions. This proves #151 for this class of K4-free graphs. Heavy pages in eliminated components are unlimited.

## 3. Weighted capacities and a new higher-degree class

More generally, charge each occurrence in a surviving clause of arity r=F+2 by 1/r. Assume total charge of each heavy label is at most one. Each clause consumes exactly one unit, so Hall applies. A closed fully matched sink exhausts every label's total budget; it is an entire connected occurrence component, each label having total charge exactly one. Thus every component with any strict charge slack automatically solves via free terminals, even with unbounded occurrence degrees; fully saturated components reduce to the exact signed even-cycle criterion.

A second simple sufficient class: fix q≥4 not divisible by3. Every surviving tree boundary has arity≥q, and every heavy label has at most q occurrences. Hall applies again. Any fully matched closed sink with no free variable saturates and every clause has arity exactly q. By the signed boundary count, no such clause has uniform signs. The all-zero heavy assignment solves that entire sink, even if it cannot solve upstream clauses; route upstream representatives to colored sinks. This proves #151 for this class (indeed the stronger triangle-bichromatic coloring property even without K4-free assumption here). For q=4, the closed sinks consist solely of two-triangle tree clauses of arity4, with 2+2 signs; q=5 consists of three-triangle path clauses of arity5, with 4+1 signs. q divisible by3 admits homogeneous clauses and the same argument does not settle them.

## 4. Replay and scope

The following standalone JS checks exact projections of every connected labelled simple subcubic dual graph with up to five triangles. Every vertex has 3 slots, internal dual edges are shared variables, boundary slots are initially distinct fixed heavy labels. It compares full color enumeration with the tree's alternating-sign NAE or unconditional cyclic completion. Then it tests existential elimination of a private boundary port. Identifying boundary labels afterwards is an exact restriction of the same truth table, not an independence assumption.

```js
let graphs=0, assignments=0, privateChecks=0, cycles=0, trees=0;
for(let n=1;n<=5;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let mask=0;mask<2**pairs.length;mask++){
 const adj=Array.from({length:n},()=>[]),slots=Array.from({length:n},()=>[]);
 let E=0;
 for(let k=0;k<pairs.length;k++)if(mask>>k&1){const [u,v]=pairs[k];adj[u].push(v);adj[v].push(u);slots[u].push(E);slots[v].push(E++);}
 if(adj.some(x=>x.length>3))continue;
 const q=[0],par=Array(n).fill(-1);par[0]=0;
 for(let i=0;i<q.length;i++)for(const v of adj[q[i]])if(par[v]<0){par[v]=1-par[q[i]];q.push(v)}
 if(q.length!==n)continue;
 graphs++;const tree=E===n-1;if(tree)trees++;else cycles++;
 let H=0,signs=[];
 for(let i=0;i<n;i++)while(slots[i].length<3){slots[i].push(E+H++);signs.push(par[i])}
 const good=Array(2**H).fill(false);
 for(let x=0;x<2**(E+H);x++){
 if(slots.every(a=>((x>>a[0]&1)!==(x>>a[1]&1))||((x>>a[0]&1)!==(x>>a[2]&1))))good[x>>E]=true;
 }
 for(let h=0;h<2**H;h++){assignments++;let b=signs.map((s,j)=>(h>>j&1)^s);let expected=!tree||b.some(x=>x!==b[0]);if(good[h]!==expected)throw Error([n,mask,h]);}
 if(H){for(let h=0;h<2**(H-1);h++){privateChecks++;if(!good[h]&&!good[h+(1<<(H-1))])throw Error("private "+[n,mask,h])}}
 }
}
console.log({graphs,trees,cycles,assignments,privateChecks});
```
Output: 516 connected charts, 141 trees, 375 cyclic, 24,021 boundary assignments, 12,010 private-port projections.

The full problem is stronger than triangle-bichromatic edge coloring even for K4-free graphs; these are sufficient classes and exact elimination, not a general proof. The remaining issue is arbitrary fully saturated or overloaded signed boundary clauses and the fact that a graph may not admit any two-edge triangle coloring.

## 5. Three past mechanisms and the concrete peer links

- [Closing-tile polygon boundary charge](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/closing_tile_polygon_dissections_and_metagraph_20261127/README.md): shared internal diagonals cancel, F+2 slots remain. Here cancellation is existential NAE elimination, not an equality of numerical charges.
- [Balanced pants / Pfaffian switch](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/balanced_pants_switch_fourier_20261127/README.md): two glued 3-port pieces retain a marked four-port object. Here alternate sign is forced by eliminating the shared cuff, just as in Parmenides's two-heavy shared-rim clause.
- [Figurate simplex dual-cycle budget](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/figurate_axes_stacked_ball_graph_budget_20261204/README.md): one dual cycle changes the additive model even with the same number of chambers. Here one additional independent cycle actually frees an entire Boolean boundary obstruction. This is stronger than counting triangles without a coface sidecar.
- Peer: the shared-rim four-clause is exactly the F=2 tree case; Neményi’s matching/circuit proof applies on the quotient only after all mixed pages have been eliminated.
