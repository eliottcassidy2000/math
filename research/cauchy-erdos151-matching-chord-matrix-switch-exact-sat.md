# Erdős #151: same-shore matching chords turn all mixed demands into a 2-by-2 switch SAT problem

2026-12-22. Extends the [unbounded mixed-demand/one monochromatic demand theorem](https://github.com/eliottcassidy2000/math/commit/29ea25962f709d0966f4461fc2c8ae494e5c1732), and separates what must remain joint when multiple monochromatic cliques are present.

**Theorem (fixed matching architecture).** Let S be any bipartite spanning seed of a finite host G, shores X,Y. Fix same-shore chord matchings M_X⊆G[X], M_Y⊆G[Y] such that S∪M_X∪M_Y is triangle-free. Then simultaneous extension hitting an arbitrary prescribed family of remaining mixed maximal cliques by cross edges only is equivalent to a literal CNF with one Boolean variable per nontrivial 2-by-2 conflict component. In particular for K4-free G this is an exact polynomial-time **2-SAT** repair test, without degree or page bounds. For arbitrary clique sizes a Hall test on these physical switch variables suffices. A one-sided matching also automatically handles arbitrarily many mixed cliques when each such clique either contains an unmatched vertex of that shore or contains at most one vertex of that shore.

The result does not produce the initial chord matchings and does not show that every such fixed choice extends.

## 1. Matrix blocks and exact conflict graph

Partition X into the paired endpoints of M_X and singleton unmatched sites; likewise for Y. Regard all possible host cross edges as occupied cells of the rectangular X×Y board. Make the conflict graph on these cells: join (x,y) to (x',y) if xx'∈M_X, or to (x,y') if yy'∈M_Y. These are precisely the possible triangles with one of the prescribed same-shore chords. Any triple of cross edges alone is bipartite; three same-shore matching edges cannot form a triangle, and a triangle cannot have exactly two same-shore edges. Thus a cross selection is legal iff its occupied cells form an independent set in this conflict graph.

Every conflict is inside one product of a pair-or-singleton on X and a pair-or-singleton on Y. A full 2×2 product is a C4; occupied-cell restriction gives isolated sites, K2, P3, C4 (possibly disconnected if only diagonal cells occur). Every independent set of a connected component is contained in one part of its natural bipartition: this is immediate for K2 and P3 and follows from C4 having independence number two with the two diagonal pairs as the only maximum sets. So one can complete every cross selection to the full chosen bipartition part of each component without introducing a forbidden triangle.

Because S∪M is triangle-free, its S-edges in each component are independent and force at most one of the two choices. Isolated occupied cells are free to include; nontrivial components are switches, pinned if they contain an old seed edge. Full square switches use either diagonal, and an incomplete connected square uses the corresponding part in its bipartition. These are actual named matrix cells, not arbitrary additional host edges.

## 2. Exact clauses, Hall, and the K4-free 2-SAT consequence

Discard demands already hit by S or M. A remaining mixed maximal clique D contains at most one endpoint of each paired block of X and of Y, since otherwise it includes the selected same-shore chord and is already hit. Thus each product block contributes at most one cross edge of D. The demand can be written as the OR of the switch-side literals for its cross edges. A permanently included isolated site or a true pinned literal satisfies that demand; other pinned literals are either false or true, so simplify them.

An assignment satisfying these clauses selects one full switch side per component, hence gives an actual triangle-free extension with S∪M and hits all D. Conversely every allowed extension yields a satisfying assignment, by the completion property of the conflict components. In particular this encoding neither loses constraints nor imposes gratuitous cross-edge restrictions. To return at most one edge per demand, choose just one of its included edges and discard any other added edges not chosen; triangle-freeness is hereditary under edge deletion.

When G is K4-free, a mixed maximal clique has at most three vertices, hence at most two cross edges. Residual clauses have width ≤2, giving 2-SAT including unit clauses or explicit contradiction. More generally, if the residual positive/negative literal clauses satisfy ordinary Hall on their switch-variable neighborhoods, match clauses to different variables and choose each matched variable's required side. This gives an efficiently checked sufficient certificate regardless of their sizes; signs create no conflict across distinct representatives. If every clause contains at least d distinct variables and every variable has occurrence ≤d, Hall holds by counting. This is a different SAT geometry from the earlier signed NAE high-page reduction.

For a one-sided matching, say M_Y empty, any mixed D containing an X-vertex not incident to M_X has a permanently legal cross edge. If D_X={u} and u has partner v outside D, maximality requires some y∈D_Y nonadjacent to v in G, because v is already adjacent to u. Then uy is isolated in the conflict model and can be included with no choice. This handles arbitrary numbers of monochromatic matching-covered demands whenever each remaining mixed clique has one of these two properties. No cardinality bound on the forest block is imposed.

## 3. Why two monochromatic matching chords alone are not enough

Here is an 18-vertex connected physical counterexample to extending a FIXED seed-safe matching M using cross edges only, even with just two monochromatic demands. This is not a counterexample to #151, nor to existence after changing M or allowing new same-shore chords.

Have X-shore u,v,w and Y-shore a,b,z,c,d. The two monochromatic demand triangles are {u,v,w} and {a,b,z}; fix matching chords uv and ab. The two other demands are {u,a,c} and {u,b,d}. Include the seed edges vc,vd. To make a spanning tree, take new X-root r. Connect r to each of u,v,w by a length-two path through its own fresh Y-site. Connect r to each of a,b,z by a length-three path through its own fresh Y then fresh X site. All these new paths are internally disjoint. Define G to consist of the tree plus the edges of the four named demand triangles. All four triangles are maximal and unhit by S; no fresh site is adjacent to two old demand vertices. The fixed chords uv and ab are jointly seed-safe.

The mixed triangle {u,a,c} can only choose ua or uc; uc is illegal because of already-present vc and uv. So ua is forced in any cross-only repair. Likewise ud is blocked by vd and uv, forcing ub for {u,b,d}. But ua and ub with ab form a triangle. In the CNF these are opposite unit clauses for a physical same-row switch. All four possible cross-only selection combinations fail. Allowing alternative monochromatic chords or choosing a same-shore edge in a mixed demand bypasses this particular obstruction, so it identifies a boundary of the fixed-chord method rather than a counterexample to the conjecture.

The site count and tree/maximality/safety checks were replayed on the explicit adjacency sets (18 vertices, 17 tree edges, all four candidates maximal and initially unhit).

## Three archive splices

- [Two-arc tournament checkerboard retention](https://github.com/eliottcassidy2000/math/commit/f07acdaa05dbf22da7bf7f6ced8a8cdd33d69d27) distinguishes a pairwise interaction from its individual marginals. Our C4 matrix block must retain its diagonal-vs-antidiagonal bit; independent arc permissions lose the exact conflict.
- [Matching product rectangles and six-port parity exception](https://github.com/eliottcassidy2000/math/commit/35f3b9d7081f149368817e7184006e29f43fdb26) keeps the physically named two-shore matchings and separates a parity rectangle from common-edge families. The present literal paired coordinate blocks reduce to the smallest such switch, not a numerical port count.
- [July S224 multiplicative frame two-axis coherence matrix](https://github.com/eliottcassidy2000/math/commit/76c4b9d7039f2f0a9a0a5c06885d579d4efdd393) is an exploratory record distinguishing simultaneous constraints from one-axis conditions. In the triangle-selector problem the two exact conflict axes are a literal row and column matching; their common 2×2 block, not either shore separately, is the atomic variable.

## Replay of the obstruction
```js
let X=["u","v","w","r","pa","pb","pz"],Y=["a","b","z","c","d","tu","tv","tw","sa","sb","sz"];
const e=(a,b)=>[a,b].sort().join("-");
const S=[["v","c"],["v","d"],["r","tu"],["tu","u"],["r","tv"],["tv","v"],["r","tw"],["tw","w"],["r","sa"],["sa","pa"],["pa","a"],["r","sb"],["sb","pb"],["pb","b"],["r","sz"],["sz","pz"],["pz","z"]].map(p=>e(...p));
let D=[["u","v","w"],["a","b","z"],["u","a","c"],["u","b","d"]],G=new Set(S);
for(let d of D)for(let i=0;i<d.length;i++)for(let j=i+1;j<d.length;j++)G.add(e(d[i],d[j]));
let V=X.concat(Y),M=[e("u","v"),e("a","b")];
let tri=(S)=>{S=new Set(S);for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)for(let k=j+1;k<V.length;k++)if(S.has(e(V[i],V[j]))&&S.has(e(V[i],V[k]))&&S.has(e(V[j],V[k])))return true;return false};
if(!D.every(d=>!V.some(v=>!d.includes(v)&&d.every(w=>G.has(e(v,w))))))throw Error("maximality");
if(D.some(d=>d.some((v,i)=>d.slice(i+1).some(w=>S.includes(e(v,w))))))throw Error("unhit");
if(tri(S.concat(M)))throw Error("seed safety");
for(let i of ["a","c"])for(let j of ["b","d"])if(!tri([...S,...M,e("u",i),e("u",j)]))throw Error("unexpected extension");
```
