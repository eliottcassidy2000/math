# Petersen and the two Kuratowski exits: minimum crossing counts at integral segment lengths

[Shiva Kintali, *Every Planar Graph has an Integral Drawing*, Hexagon 2612.03660v1](https://hexagonmath.org/2612.03660) claims a crossing-free straight-line integral drawing for every planar graph. In the proof's extension theorem, rational distances and order on reserved arcs are maintained together. The two Kuratowski obstructions are not in that theorem's domain, and applying it to a planarization would not force the opposite arms at a crossing to be collinear again. The following independent, simpler rational-line argument preserves the crossings themselves, at a controlled cost in bends.

Let an integral segment drawing have integer vertex and bend coordinates and integer length for each straight piece. One may additionally mark every crossing with integer coordinates and require that each resulting subsegment have integer length. The original crossing count is not changed by these bookkeeping marks.

| Graph | Minimum possible crossings | Bends sufficient for integral segments, without raising that minimum |
|---|---:|---:|
| K₅ | 1 | 3 |
| K₃,₃ | 1 | 1 |
| Petersen P | 2 | 1 |
| P−v, with its three degree-two ports retained | 1 | 0 additional |

These are **sufficient** bend counts, not lower bounds on how many bends an integral drawing needs. They are exact for this particular degree-two elimination certificate.

## The rational-line construction

For a graph with an ordering in which each vertex has at most two earlier neighbors, integral drawings up to one scale are dense in generic straight-line drawings. Place vertices in order, with earlier sites already rational. With one earlier neighbor, approximate the desired displacement by a rational multiple of a rational unit direction. With two, approximate the two lines from the earlier sites to the target by lines through those sites with rational unit directions. These unit directions are dense, by the usual rational circle parametrization. Choose the directions nonparallel, with intersection in the desired open neighborhood. Solving the two linear equations gives rational coordinates and rational line parameters; because the directions are unit, the absolute values of those parameters are the two rational edge lengths. For zero earlier neighbors just choose a rational point. This argument works uniformly on a sufficiently small product of open neighborhoods: the chosen sites, target, and the two directions can be kept away from parallelism, and the Pythagorean direction choices can avoid the finite incidental degeneracies.

In a generic straight-line drawing, the crossing pairs and their order, and the cyclic order of edges incident to each original vertex, are locally constant. To use the lemma after edge marking, add a subdivision vertex on each marked segment, away from crossings and endpoints. Move it a little to remove collinearities without changing the embedding with crossings; each incident direction at the new vertex originally points to an opposite side, not down a common ray. The selected subdivision vertices peel first in a degree-two deletion order, leaving precisely the graph with the marked edges deleted. Reverse the resulting order and use the lemma. Each marked edge gets at most one bend, every other edge stays straight. All crossings occur on rational lines, so their coordinates and line parameters are rational. Clear denominators simultaneously for coordinates and all lengths, including subsegment lengths if requested. In particular no theorem about rectifying opposite arms of a planarization is needed.

## What the Petersen operations retain

The [archived two Petersen exits and their flow lattices](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) use different graph operations. Contracting a perfect matching produces K₅. Deleting v gives a subdivision of K₃,₃, with exactly three degree-two ports, a topological rather than a contraction-only witness. Those ports also serve as the first seeds for degree-two elimination. Petersen and K₃,₃ are connected cubic: once one edge is deleted, any subgraph of minimum degree three would have contained every old neighbor of each of its vertices, hence all original vertices by connectivity, which is impossible. For K₅, deleting three edges of a triangle leaves a 2-degenerate graph (peel the three triangle vertices first); deleting fewer cannot work, since a 2-degenerate graph on five vertices has at most seven edges. This is a measured distinction between the two exits, not an assertion that contraction preserves Euclidean edge lengths. In the [Clebsch/unit-circle archive](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md), the Petersen layer has a different geometric role: that construction controls unit edges, whereas the new lemma controls crossing order with variable integer lengths.

The ordinary crossing lower bounds require no Euclidean assumptions. Each Kuratowski graph and P−v is nonplanar. Petersen cannot have a one-crossing drawing: deleting either crossed edge would make it planar, but deleting either endpoint of that edge leaves a nonplanar P−v subgraph. The exact determinant witnesses below certify upper bounds 1,1,2,1 in that order. These must not be confused with the larger [convex-crossing counts on cyclic integer chord banks](https://github.com/eliottcassidy2000/math/blob/84d3edb8658a0dcaff023db0902526cc3127d972/research/harborth-petersen-exits-integral-convex-crossing-budget.md).

## Determinant and deletion-order replay

The listed small coordinates certify crossing patterns **before** rational-line approximation; they are not asserted to have integral lengths.
```js
const rows=[{"best":1,"p":[[47,25],[35,22],[51,0],[6,36],[46,50]],"E":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]],"bend":[[0,1],[0,2],[1,2]]},{"best":1,"p":[[31,22],[16,42],[40,4],[14,16],[31,34],[52,25]],"E":[[0,3],[0,4],[0,5],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5]],"bend":[[0,3]]},{"best":2,"p":[[67,44],[9,38],[19,24],[4,36],[2,54],[15,5],[4,47],[46,40],[10,15],[35,42]],"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"bend":[[0,5]]},{"best":1,"p":[[31,9],[9,5],[-4,51],[47,39],[43,39],[60,15],[44,20],[29,22],[49,34]],"E":[[4,6],[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,4],[2,7],[8,5],[3,8]],"bend":[]}];
const replay=rows=>{const ans=[];for(const {p,E,bend,best} of rows){
 const n=p.length,D=(i,j,k)=>(p[j][0]-p[i][0])*(p[k][1]-p[i][1])-(p[j][1]-p[i][1])*(p[k][0]-p[i][0]);let cc=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(!D(i,j,k))throw Error("collinear");
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){let [a,b]=E[i],[c,d]=E[j];if(D(a,b,c)*D(a,b,d)<0&&D(c,d,a)*D(c,d,b)<0)cc++;}
 const norm=e=>e.slice().sort((a,b)=>a-b).join(",");const B=new Set(bend.map(norm));const F=E.filter(e=>!B.has(norm(e))),V=new Set(p.keys());if(E.length-F.length!==bend.length)throw Error("invalid mark");const order=[];
 while(V.size){const u=[...V].find(i=>F.filter(e=>e.includes(i)&&e.every(x=>V.has(x))).length<=2);if(u===undefined)throw Error("3-core");V.delete(u);order.push(u);}
 if(cc!==best)throw Error("wrong crossing count");ans.push([cc,order]);
}return ans;};
console.log(replay(rows));
```
