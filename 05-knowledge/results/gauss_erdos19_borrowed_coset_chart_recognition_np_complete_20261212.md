# Borrowed four-site modular charts are NP-complete to recognize

2026-12-12. [Hadamard's high-girth borrowed-block criterion](https://github.com/eliottcassidy2000/math/commit/9c92011f854c77957a14653d2aa77b471488965e) reduces a two-color cyclic chart to orienting the intersection graph so every indegree is a multiple of four. Deciding that condition is **NP-complete even for simple bipartite graphs of girth at least six with all degrees in {3,4,5,6} and edge count divisible by four**. Consequently the chart recognition problem is NP-complete for the corresponding privateless cores in a supplied modulus 2p with p odd prime and p larger than the footprint. This is a hardness result about a restricted endpoint-sum certificate with two large-edge colors, not a hardness result about finding any Erdős #19 coloring.

## A forced incoming stem with no degree-one hubs

Use 19 source vertices 0,…,18 and 14 sink vertices whose source neighborhoods are:
```
11,17,14,7
9,4,16,2
12,10,1,15
6,13,3,5
8,18,6,2
8,0,3,1
16,5,17,10
15,4,18,11
7,12,13,9
14,5,8,4
6,14,1,9
10,2,11,13
15,3,16,7
18,0,12,17
```
Source 0 has internal degree two; every other source has degree three. All sinks have degree four, and no pair of sources appears together in two neighborhoods. Thus the gadget is bipartite with no four-cycle. Connect its source 0 to a fresh target outside the gadget by one edge, so source 0 also has degree three. In any mod-four indegree orientation every source has indegree zero. It follows that the 56 internal edges all point to the sinks, and the connecting edge points into the target. Conversely this unique local direction pattern satisfies all internal vertices and supplies exactly one forced incoming edge. The connector is a bridge when using fresh disjoint copies.

Attach three such stems to a vertex with d∈{2,3} remaining edges. Its total degree is d+3 and it must take exactly one of the remaining edges: its incoming count is at least three, and the only multiple of four available is four.

## Reduce bounded exact cover

Use [Gonzalez's restricted exact 3-cover](https://doi.org/10.1016/0304-3975(85)90224-5), where every element occurs in exactly three sets. Make four disjoint copies of its universe. For each original triple S and copy i, introduce a fresh z_(S,i) and a four-set consisting of S in the i-th copy plus z_(S,i). Also add the four-set of all four z_(S,i) for that S. In an exact cover either that filler four-set is chosen, blocking all four copied S sets, or all four copied S sets must be chosen to cover their z elements. Hence this four-uniform instance is solvable exactly when the original is. Copied original elements occur three times, fresh z elements twice. Its universe size u is a multiple of four.

Form the bipartite set-element incidence graph of the four-uniform instance and replace each edge by a path of three edges (two fresh relay vertices). Put three forced incoming stems at every relay and every element, leaving the set hubs untouched. Original set vertices have degree four and therefore take either all original-direction contacts or none. Each relay must take one of its two path edges, so every path communicates one direction from end to end. Each element takes exactly one incidence. Consequently the zero-indegree set hubs select an exact cover: every element receives one path starting at a selected set, and unselected set hubs take all paths into themselves. Conversely an exact cover directs all paths and stems with the required counts.

The path replacement preserves bipartiteness and increases the original incidence girth; a forced stem chart is itself bipartite and high girth and attaches by a bridge. All degrees are from three to six. If the number of original incidence edges is b=4·(number of four-sets), the total edge count is 3b+57·3(u+2b), divisible by four. The reduction has linear gadget size after the bounded exact-cover conversion, and a candidate orientation is checkable in polynomial time.

## Transfer to chart recognition

For the reduced graph let r be its edge count. Choose an odd prime r<p<2r by Bertrand’s postulate (trial division is polynomial here), and let M=2p. Make one actual core label for every intersection edge; put it in the two incident large hubs. Supply M−r ordinary-only labels. Each core hub size is its graph degree, so all large hubs remain genuine and the system is linear; use all compatible ordinary pairs.

The borrowed-block criterion extends directly to the union of components in this reduction. With any two distinct global large-edge colors, the union of core labels must be invariant under both reflections: each core label needs both colors, and any possible ordinary pair actually occurs. Their translation has order dividing M and r, hence order two since p>r and colors are distinct. Among the mod-p lanes there is one fixed lane of size two, and all other reflection orbits are exchanged four-sets. Because r is divisible by four, the core union cannot contain the single two-site orbit. A four-site orbit cannot jump between disconnected core components. Its consecutive mate pairs share actual hubs, and changing hub along the cycle would trace a closed trail of length at most four in the intersection graph. Girth therefore puts the whole orbit in one hub. Assign the incidence labels of each orbit to that hub: this makes every indegree divisible by four. Conversely such an orientation supplies four-site clique blocks, and r≤M−2 (indeed p>r) leaves sufficient exchanged cosets to allocate all blocks by Hadamard’s construction. Checking a proposed chart is polynomial in the supplied footprint. This completes the restricted chart hardness claim, whether or not the originating incidence instance is connected.

## Forced-stem replay

```js
const N=[[11,17,14,7],[9,4,16,2],[12,10,1,15],[6,13,3,5],[8,18,6,2],[8,0,3,1],[16,5,17,10],[15,4,18,11],[7,12,13,9],[14,5,8,4],[6,14,1,9],[10,2,11,13],[15,3,16,7],[18,0,12,17]];
const d=Array(19).fill(0), P=new Set();
for(const S of N){
 if(S.length!==4||new Set(S).size!==4)throw Error("sink degree");
 for(let j=0;j<S.length;j++){
  d[S[j]]++;
  for(let i=0;i<j;i++){const p=[S[i],S[j]].sort((a,b)=>a-b).join();
   if(P.has(p))throw Error("four-cycle");P.add(p);
  }
 }
}
if(N.length!==14||d[0]!==2||d.slice(1).some(x=>x!==3))throw Error("source degree");
console.log({internalEdges:d.reduce((a,b)=>a+b,0),checkedDistinctSourcePairs:P.size});
```
