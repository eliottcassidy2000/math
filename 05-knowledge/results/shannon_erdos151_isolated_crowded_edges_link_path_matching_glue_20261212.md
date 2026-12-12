# Link paths forbid isolated crowded-edge components in a Ramsey obstruction

Follow [the crowded-edge gate for Erdős 151](shannon_erdos151_seven_crowded_edges_pentagon_star_rigidity_20261212.md) and the [marked link constraints](https://github.com/eliottcassidy2000/math/commit/fcaeee316316140e834f88fea67d51acedb2d063). An edge is crowded when it lies in at least three triangles. Let \(G\) be a \(K_4\)-free graph minimal under deleting vertices or edges among graphs with **no** red/blue edge-coloring avoiding monochromatic triangles. The spanning graph \(B\) of its crowded edges satisfies:

* \(B\) has no isolated vertex and no component consisting of a single edge. In particular \(|E(B)|\ge \lceil2|V(G)|/3\rceil\).
* If a vertex has exactly one crowded incident edge, its neighborhood link has at least two odd cycles sharing only the neighbor on that edge, and that edge is in at least four triangles. In particular the vertex has degree at least nine. At degree exactly nine its link is exactly two pentagons meeting at that neighbor.
* If all degrees of \(G\) are at most eight, or all edges lie in at most three triangles, then every vertex has at least two crowded incident edges, so \(|E(B)|\ge |V(G)|\).

A counterexample to [Erdős 151](https://conjectures.io/problems/erdos151-erdos-151) must contain an edge-Ramsey-minimal subgraph of this kind if it is \(K_4\)-free. The bounds apply to that subgraph, not necessarily as degree hypotheses on the entire counterexample. The exception set of the global conjecture is not classified.

## 1. A private path carries at most one forbidden pair

Fix a valid edge coloring of \(G-v\). For every edge \(ab\) of the link \(G[N(v)]\) of color \(c\), the two spoke colors \(x_a,x_b\) must avoid exactly the pair \((c,c)\). On a path, fixing the first bit forces the next bit only if the current bit equals the edge's forbidden color. Once both values are reachable, both stay reachable to the end. The whole path's relation therefore forbids at most one assignment of its two endpoint bits. A forbidden assignment occurs precisely if the edge colors alternate, and is the pair of first and last edge colors. For a cycle cut at a chosen hub, both endpoint variables are identified. Thus an even cycle cannot forbid a hub value, and an odd cycle forbids at most one. In a graph of maximum degree two made out of pair constraints each forbidding at most one of four states, all are jointly satisfiable: greedily extend along a path; for a cycle, fix an endpoint of one chosen edge to the value that makes that edge vacuous, then extend around the remaining path. Parallel edges forming a length-two cycle allow at least two pairs and also cause no obstruction.

Minimality supplies a coloring after deleting any one vertex or any edge. In particular every edge of \(G\) occurs in at least two triangles, since an edge in zero or one triangle could always be reinserted. Hence each vertex in a neighborhood link has degree at least two. If \(v\) has no crowded incident edge, its link has maximum degree two, so its spokes extend the coloring, impossible. If it has just the crowded edge \(vu\), every link vertex other than \(u\) has degree two. At \(u\) the connected component is then a bouquet of cycles, each pair meeting only at \(u\); other components are ordinary cycles. To prevent both colors at \(u\), at least two odd petals are needed. The link is triangle-free by \(K_4\)-freeness, so both have length at least five. This costs at least \(1+4+4=9\) neighbors, forces four link edges incident at \(u\), and yields the asserted exact degree-nine structure.

## 2. A pair of one-branch links always glues

Suppose \(uv\) were an isolated crowded edge of \(B\). Use a valid coloring of \(G-\{u,v\}\) and let \(A=N(u)\cap N(v)\). For every \(a\in A\), require \(ua\) and \(va\) to be oppositely colored; this already satisfies \(uva\), for either color of \(uv\).

In the link at \(u\), the unique crowded branch vertex is \(v\). Cut off that vertex. Each petal through \(v\) becomes a path whose two distinct endpoints belong to \(A\), and the paths pair those endpoints with no repeats. (Away from that component all link cycles can be solved on their own.) Thus the private paths at \(u\) impose a matching of binary constraints on its colors at \(A\), each forbidding at most one endpoint pair. The same holds at \(v\). Substitute the complementary colors at \(v\) in terms of those at \(u\). We obtain two matchings of constraints on a single set of variables, with each constraint still forbidding at most one pair. The union has maximum degree two, so the path/cycle rule solves it. Extend each private path, and color \(uv\) arbitrarily. This gives a complete coloring and the contradiction.

The graph \(B\) has no isolated vertex and no two-vertex component, so summing \(|E(B_i)|\ge |V(B_i)|-1\ge 2|V(B_i)|/3\) over its components gives the claimed bound. The degree-eight and triangle-codegree-three consequences use the single-branch requirement above. A minimal obstruction on 23, 24, or 25 labels would therefore need respectively at least 16, 16, or 17 crowded edges. At those three orders the independent-set target is the same \(H(n)=7\) (see [Small Ramsey Numbers](https://www.combinatorics.org/ojs/index.php/eljc/article/view/DS1)); this is a structural constraint, not a new small-order existence claim.

## 3. A short separate low-degree certificate

Every \(K_4\)-free graph of maximum degree at most six can be edge-colored this way, by deleting vertices and extending on the link. A bipartite link admits opposite colors on its parts. A nonbipartite triangle-free link on at most six vertices contains an induced pentagon; one optional additional vertex sees at most two of its vertices. With zero or one additional link edge the component is a pseudoforest. With two, it is a theta with three paths between the same two branch vertices. Each path forbids at most one of the four shared endpoint states, so at least one state survives. This is an elementary alternative certificate in the low-degree regime, not a new bound on the largest degree possible in an edge-Ramsey-minimal graph.

## Exact local replay

The signed path rule is tested on every word of lengths one through ten, with all four endpoint states (8,184 endpoint comparisons).

~~~js

let words=0,checks=0;
for(let len=1;len<=10;len++)for(let s=0;s<1<<len;s++){
 let fail=[];
 for(let first=0;first<2;first++)for(let last=0;last<2;last++){
  let reachable=1<<first;
  for(let i=0;i<len;i++){
   const c=s>>i&1;let nr=0;
   for(let a=0;a<2;a++)if(reachable>>a&1)for(let b=0;b<2;b++)
    if(!(a===c&&b===c))nr|=1<<b;
   reachable=nr;
  }
  if(!(reachable>>last&1))fail.push([first,last]);
  checks++;
 }
 const alternating=Array.from({length:len-1},(_,i)=>((s>>i)^(s>>(i+1)))&1).every(Boolean);
 const expected=alternating?[[s&1,s>>(len-1)&1]]:[];
 if(JSON.stringify(fail)!==JSON.stringify(expected))throw Error({len,s,fail});
 words++;
}
console.log({words,checks});
~~~
