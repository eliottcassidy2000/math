# The switching double of a thin triangle patch branches at marked primal vertices

**Proved for closed triangulated orientable surfaces.** This follows the [closed thin port rank calculation](ramanujan_erdos151_closed_thin_port_rank_and_switching_20261213.md) and the [unique-witness double-cover repair for Erdős #600](https://github.com/eliottcassidy2000/each-problem/commit/dc1eaf9e63adc42dbde14a89f508612a103bc1cf). The common mechanism is a two-sheet signed lift on named edges. The new point is that a graph cover of the **dual** is generally a *branched*, not an unbranched, cover on the primal surface.

Let K be a closed triangulation of a connected orientable surface of genus g and label the dual edges with signs. Cross a positive edge on the same sheet and a negative edge on the opposite sheet. Let O be the primal vertices whose incident signs have negative product, and put r=|O|. The lifted triangular cellulation is a two-sheet cover, with a single simple branch point above each vertex in O and nowhere else. It is connected iff the dual signs have some closed walk of negative product. When connected its genus is
```
g' = 2g − 1 + r/2.
```
On a sphere, the branch set completely determines the cover up to switches of the named face sheets, and every even branch set is realizable. On higher genus, the branch set alone is insufficient, since an unbranched cover can still carry global sign monodromy.

If the base graph is simple and includes every graph triangle as a face, the lift has that same property **iff O is independent in the base graph**. For the all-negative signs, O is precisely the odd-degree set of the primal graph, and the lifted dual is bipartite. In the independent-branch case, its cubic bipartite dual splits into three perfect matchings, so its physical edges partition into three exact-one palettes. This is a genuine triangle-patch repair at doubled face count, not a same-order repair or a solution of either unrestricted Erdős problem.

## Proof

Take two copies of every triangle. Glue the two lifted edges over each primal edge straight or crossed according to its sign, preserving the endpoint labels. The link of a primal vertex is a cyclic walk through its incident faces. One turn lifts to one turn on the same sheet exactly when the sign product is positive. In that case there are two copies of the vertex; otherwise two turns close one longer link and give a single vertex. The local map on disks is therefore unbranched or the standard double branch respectively. The edge and face interiors always lift twice. Orientation lifts from the oriented faces and remains compatible across glued edges. There are 2V−r lifted vertices, 2E edges and 2F faces, so χ'=2χ−r. A negative closed dual walk connects the sheets, and absent such a walk a consistent face switch separates them. This proves the genus formula whenever connected.

Over F₂ the primal chain of negative edges has boundary O. Every even set is a boundary of a 1-chain (pair the marked vertices and connect pairs by paths). Face switches add boundaries of faces, so on the sphere a difference chain with zero boundary is switched away. On an arbitrary surface the remaining ambiguity is exactly the class of the difference in H₁(K;F₂), after one reference chain with boundary O is chosen.

As for simplicity, the two lifted edges over any base edge have the same endpoints iff both endpoints are branch vertices. Distinct base edges cannot give duplicate endpoint pairs because the base graph is simple and its labels remain attached. If the branch set is independent, every triangle in the lifted graph projects to a graph triangle with three distinct labels, hence to a face. That face has at most one branch vertex. Its edge opposite the branch vertex, or any edge when all three are unbranched, determines a unique lifted face. The two lifted edges incident to the other corners are forced by adjacency and the original triangle, so the lifted triangle is that face. For the all-negative signs the sheet bit is a proper dual two-coloring. Hall's argument gives a perfect matching since in the cubic bipartite dual a set of vertices on one shore sends three edges each to a neighborhood of capacity three each. Remove that matching and repeat at degree two and then one.

## Exact cyclic-face budget before branching

On an orientable surface, a specified set of triangular faces can all be directed cycles in one tournament on the primal vertices **iff the face dual induced by those faces is bipartite**. To see this, fix the coherently oriented boundaries of the surface. Across a shared edge they traverse opposite ways. A chosen cyclic face has one binary decision, retaining or reversing its reference boundary. Two adjacent chosen faces must make opposite decisions exactly so that the resulting orientation on their shared edge agrees. A proper dual two-coloring gives that agreement, and all unprescribed graph edges and missing tournament arcs may be oriented arbitrarily. This statement only counts the specified faces, not additional cyclic triangles in a full tournament completion.

Consequently the fewest original faces one must leave without a cyclicity requirement equals the minimum size of a vertex set hitting every odd cycle in the dual. On an odd k-rim bipyramid the dual is the k-prism: the two disjoint odd rails force at least two omitted faces, and deleting a corresponding pair leaves a bipartite ladder. Exactly 2k−2 faces can therefore be made cyclic at the original order; after the branched double all 4k lifted faces can be cyclic. This does not contradict the [book-preserving unbranched-cover obstruction](https://github.com/eliottcassidy2000/math/commit/203a1cc9178a4da4abeb99c56daf49c4e01620cd): at each branched apex the odd primal link itself is doubled. The cover is unbranched over each face interior, not at that apex.

## Checks and limits

The odd k-rim bipyramid has its two nonadjacent apices branched and lifts to the even 2k-rim bipyramid: the rim circle surrounds one branch point and hence lifts as one doubled circle. Its two-spoke locks disappear upstairs. The tetrahedral fixture has four branch vertices and its cover is a torus with parallel lifted edges; it cannot be used as a simple thin patch without a further operation. For even bipyramids there is no branching and the spherical lift splits into two copies. These fixtures distinguish the underlying surface, simple-graph realization, and named switching data. The canonical relative four-vertex involution in the [archived (f/g) handoff](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) is a separate operation, not this cover.

The replay counts lifted vertices and Euler characteristic for eight bipyramids and all 64 sign assignments on the tetrahedron:
```js
function build(F,neg){
 const id=new Map(),E=[];
 const n=1+Math.max(...F.flat());
 F.forEach((t,f)=>t.forEach((u,k)=>{
  const v=t[(k+1)%3],a=Math.min(u,v),b=Math.max(u,v),key=a+','+b;
  if(!id.has(key))id.set(key,E.push({a,b,ff:[]})-1);
  E[id.get(key)].ff.push(f);
 }));
 const par=Array.from({length:6*F.length},(_,i)=>i);
 function root(x){while(x!==par[x])x=par[x];return x}
 function corner(f,s,v){return 6*f+3*s+F[f].indexOf(v)}
 const odd=Array(n).fill(0),deg=Array(n).fill(0);
 for(let e=0;e<E.length;e++){
  const {a,b,ff:[f,g]}=E[e],w=neg(e);
  for(const v of [a,b]){
   odd[v]^=w;deg[v]++;
   for(let s=0;s<2;s++)par[root(corner(f,s,v))]=root(corner(g,s^w,v));
  }
 }
 for(let v=0;v<n;v++){
  const lifts=new Set();
  F.forEach((t,f)=>{if(t.includes(v))for(let s=0;s<2;s++)lifts.add(root(corner(f,s,v)))});
  if(lifts.size!==2-odd[v])throw Error('branch count');
 }
 const LF=F.flatMap((t,f)=>[0,1].map(s=>t.map(v=>root(corner(f,s,v)))));
 const V=new Set(LF.flat()).size, chi=V-2*E.length+LF.length;
 if(chi!==4-odd.reduce((a,b)=>a+b,0))throw Error('Euler mismatch');
 return {chi,odd:odd.reduce((a,b)=>a+b,0),V};
}
const bp=k=>Array.from({length:k},(_,i)=>[[k,i,(i+1)%k],[k+1,i,(i+1)%k]]).flat();
const samples=Array.from({length:8},(_,i)=>build(bp(i+4),()=>1));
let states=0;
for(let p=0;p<64;p++){
 build([[0,1,2],[0,1,3],[0,2,3],[1,2,3]],e=>p>>e&1);states++;
}
console.log({samples,states});
```
