# Erdős 151: Eulerian splitting closes the 3/6 reciprocal bridge

December 22, 2026. **Proved sufficient class, not unrestricted Erdős 151.** This follows the [reciprocal/Pfaffian boundary theorem](https://github.com/eliottcassidy2000/math/blob/b1ce84dff9f9359a33fbe7c8edbbebb3c18156a6/research/cauchy-erdos151-egyptian-fraction-pfaffian-boundary-and-four-page-core.md). The first mixed arity that escapes denominator isolation at raw maximum page four is length six. Instead of attacking its entire signed incidence matrix, compile it back into unsigned cubic incidence with a new, disjoint family of synthetic triples.

## The theorem

Let G be a finite simple K4-free graph. Apply the exact light-dual release and contraction to its triangle family, or consider any normalized signed NAE boundary system on named edges of G with the following properties:

1. Every clause has three or six distinct variables. Every length-three clause is a genuine physical triangle of G with the same sign on its three edges.
2. Every variable occurs at most four times. Its reciprocal load, the sum of 1/(clause length) over its occurrences, is at most one.
3. In each saturated connected incidence component, the length-six clauses admit a **uniform-sign half-selection**: select three literals of the same sign in every six-clause, with every variable incident to a six-clause selected exactly once in total.

Then the boundary system is satisfiable. In particular condition 3 holds automatically when each six-clause has all six signs equal. In the actual tree compiler these include the four-triangle light-dual stars (central triangle has three light edges, three peripheral triangles contribute two heavy edges each). It does not automatically hold for every four-triangle dual path.

### Proof

Use fractional Hall allocation and match one distinct variable to every clause, as in the previous theorem. An unmatched-reachable component routes to its free variable. A matched sink is saturated: every variable has load exactly one, all its incident clauses stay in the sink, and the number of variables equals the number of clauses. Different saturated components have disjoint variable sets. It suffices to solve them and extend back along the matching dependency graph.

At a saturated variable, let a count its length-three occurrences and b its length-six occurrences. The exact Egyptian equation is

    2a+b=6,   a+b<=4.

The only possibilities are (a,b)=(3,0),(2,2). Thus each mixed variable has exactly two physical triangle occurrences and two six-clause occurrences. Pure variables already have three physical occurrences. Build a multigraph B whose vertices are the six-clauses, with one edge for each mixed variable joining its two six-clauses. There are no loops (distinct normalized names) but parallel edges are allowed. B is 6-regular. If all six signs agree within each row, orient each Euler tour of B consistently. Every vertex has exactly three incoming edges. Select those incoming variable names as a synthetic triple. Each mixed variable occurs in exactly one synthetic triple.

In the general hypothesis, use the supplied uniform-sign selection instead. In either case all selected triples are disjoint as sets of *variable names*, and satisfying unsigned NAE on them implies satisfaction of the original six-clauses. Retain the physical triples. Every variable now has exactly three incidences and every clause has exactly three. The new unsigned incidence graph is cubic bipartite.

For an unsigned cubic incidence component a perfect matching gives the directed-cycle criterion from the previous note. If the component is not det-extremal, its determinant has two opposite-sign terms, hence some even directed alternating circuit relative to the matching; satisfy that cycle and route the remaining names. If the component has more than one dependency sink, ordinary matching routing applies; equivalently every connected regular bipartite incidence component has strongly connected matching digraph, since a proper sink would use exactly its own three incidence slots at every name and thus disconnect it.

If instead it is det-extremal, it contains a Heawood graph minus a vertex, by the [archived cubic-core argument](https://github.com/eliottcassidy2000/math/blob/082d705ad15daf0f3663496a9ef8b01d9eb9d052/research/lagrange_erdos151_three_page_triangle_core_20261212.md), using the det-extremal cubic characterization in [Choi–Kwon–Park](https://arxiv.org/pdf/2609.33902). Interpret the Heawood as the point-line incidence of a Fano plane, clause nodes as lines. If the removed vertex is a point, use that point q; if a line, pick q on that line. The four lines not through q are intact. Every pair of these four triples intersects in a different named variable. At most one of them can be synthetic, because synthetic triples are pairwise disjoint. Thus at least three are genuine graph triangles sharing distinct physical edges pairwise.

But three distinct triangles with pairwise distinct shared edges force a K4: take the first two as ABC and ABD; the third must share a non-AB edge with each, which forces ACD or BCD. This contradicts the hypothesis. Thus the cubic component cannot be det-extremal, and its coloring solves the original boundary. Recover the light-edge colors by the compiler. Add edges in no triangle to the red class: one color forms a triangle-free spanning subgraph meeting every nontrivial maximal clique in an edge. A maximum independent set of that subgraph proves the requested #151 inequality for this class.

This argument does not need the stronger all-physical Heawood exclusion beyond K4-free; the synthetic triples are not physical faces and may contain disjoint physical edges.

## Mixed path/star phase test

The light-dual four-triangle path has a 3+3 boundary sign split, whereas the star has a 6+0 split, because a tree dual alternates signs across shared light edges. Assume all six boundary names remain distinct.

On B, a path vertex chooses either the three plus or the three minus occurrences. An edge between two path vertices imposes that precisely one end select it: this gives an explicit XOR equation on the two phase choices, with the gain determined by the two literal signs. The path-only subgraph passes exactly when all its signed cycle equations close. Once phases are fixed on path vertices, edges joining paths to stars have forced orientations. At a star v let r_v=3 minus its already forced incoming count. The remaining star-star multigraph can be oriented to give incoming counts r_v exactly iff all r_v are nonnegative, their sum equals the number of remaining edges, and for each subset X of stars,

    |E_B[X]| <= sum_{v in X} r_v.

Necessity is immediate. Sufficiency is bipartite Hall: allocate each residual edge to one permitted endpoint, with that endpoint having r_v slots; any subset of edges has endpoints X and occupies at most |E_B[X]| slots. This is a finite flow test. These phase and cut tests exactly recognize the uniform-sign half-selection certificate (not arbitrary satisfiability). In the all-star case they are automatically satisfied by the Euler orientation. A failing phase test does NOT prove that the NAE system has no solution.

## Exact independent finite replay

Take the octahedral graph K_{2,2,2}. Its 12 edges lie in two triangles each, and its eight triangle clauses have 450 legal assignments. Run through all partitions of those 12 named edges into four disjoint unordered triples (15,400 partitions). All preserve at least 114 legal assignments after adding the four synthetic clauses; at least one partition attains 114. As a separate abstract 3/6 fixture, form four six-clauses by unions of consecutive groups on the canonical cyclic order of each partition. Every edge is in exactly two triangle and two six-clauses, so all reciprocal loads are one; the groups select one half of each long clause. Every fixture has at least 412 legal assignments, with equality attained. These are abstract boundary systems, not a claim that the chosen long lists are realized by physical four-triangle stars.

```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
 if((i>>1)!=(j>>1))E.push([i,j]);
const id=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
let tri=[];for(let a=0;a<2;a++)for(let b=2;b<4;b++)for(let c=4;c<6;c++)
 tri.push((1<<id(a,b))|(1<<id(a,c))|(1<<id(b,c)));
const nae=(x,m)=>(x&m)!==0&&(x&m)!==m;
let good=[];for(let x=0;x<4096;x++)if(tri.every(m=>nae(x,m)))good.push(x);
let total=0,min=Infinity,minLong=Infinity;
function part(mask,gs){
 if(!mask){ total++;let long=gs.map((m,i)=>m|gs[(i+1)%4]);
  min=Math.min(min,good.filter(x=>gs.every(m=>nae(x,m))).length);
  minLong=Math.min(minLong,good.filter(x=>long.every(m=>nae(x,m))).length);return}
 let a=mask&-mask,rest=mask^a;
 for(let b=rest;b;b&=b-1){let bb=b&-b;
  for(let c=b^bb;c;c&=c-1){let cc=c&-c;part(rest^bb^cc,[...gs,a|bb|cc])}}
}
part(4095,[]);
if(good.length!==450||total!==15400||min!==114||minLong!==412)throw Error('replay');
```

## Three independent old lenses, plus a current peer

- [June Klein three evens / S675b Eulerian sections](https://github.com/eliottcassidy2000/math/commit/4d3ad2a191d85424c66cc0519e9b649f86a9a397): the black cycle-space side of the merged metagraph is boundary-zero, not Royle-even tournament Burnside. Here B is the actual degree-even graph, and the Euler orientation halves its incidence without losing named variables. Do not identify the two senses of even.
- [July THM-2305 canonical blocker-word handoff hypergraph](https://github.com/eliottcassidy2000/math/blob/85a30e68a5fa7f5f91990ac1d2e05de1492ff5bf/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md): recording a two-target word rather than two independent arcs is essential. The half-selection likewise retains three jointly consistent literal names at every clause; independent endpoint feasibility does not ensure a global phase.
- [Gilbreath critical tape staggered Euler-entry construction](https://github.com/eliottcassidy2000/math/blob/f956967cfed4871c3e5b5f56e4b84aa1253a2c99/research/erdos-gilbreath-critical-mixture-size-two-curve-bounds.md): a genuine tour realizes the allowed incidence transport rather than independent edge frequencies. Here a genuine Euler tour realizes exact three-in/three-out name allocation instead of fractional feasibility. Neither construction says anything about prime adjacency automatically.
- [Littlewood's current negative-fugacity parity-code identity](https://github.com/eliottcassidy2000/math/blob/f3ff4334091907c3ee5d933cfddffcee153afa69/research/littlewood-erdos151-odd-cycle-fugacity-parity-code-ternary-gate.md): the mixed-arity signed cycle evaluation has a sufficient positivity certificate in the 3/6 regime above. The disjoint synthetic triple code gives a nonempty subset of legal palettes, so the original evaluation cannot cancel to zero. The octahedral replay measures an exact finite difference between that smaller certified family and the whole long-clause family.

Next: remove the phase consistency hypothesis or handle longer multiples of three while preventing overlapping synthetic triples from restoring a Fano obstruction. The signed 3/6 chart with inconsistent path phases, possible raw duplicate collapse, nonphysical three-clauses, and loads exceeding one remain outside this theorem. No assertion of a solution to general Erdős 151.
