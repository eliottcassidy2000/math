# Exact cyclic-page loss for closed triangular surfaces

A [link MaxCut bound](https://github.com/eliottcassidy2000/abstract-structures/commit/73a0e1e405963c26c49283f9d27b312f9a92eb59) shows why a book-preserving cover cannot make all the triangles cyclic if a vertex link has an odd cycle. For closed thin triangulations the defect has an exact global description, stronger than the separate link counts.

Let G be a finite simple graph whose triangles are the faces of a connected closed triangulated surface: every edge belongs to two faces and every vertex link is a simple cycle. No additional unmarked triangles are counted. Let F be the number of faces and T the set of vertices of odd degree. Let τ(G,T) be the minimum number of edges in a subgraph with odd-degree set exactly T (a minimum T-join).

**Theorem.** For a triangulated sphere the optimum number of cyclic faces in an ordinary orientation is exactly F−τ(G,T). On every such closed surface the same number per sheet is the exact optimum over triangle-preserving two-sheet covers equipped with an orientation reversed by the deck involution. A two-sheet cover is allowed to be disconnected. This does not claim optimality for arbitrary asymmetric orientations on covers of nonspherical surfaces.

## A bad face is an edge, not three independent bad corners

Around a vertex v assign a bit to each incident edge according to whether it points out. A corner in a triangle is mixed if its two incident bits differ. A cyclic triangle has all three corners mixed; a transitive one has exactly one mixed corner, at its middle vertex. Mark the edge joining its two **unmixed** corners. Around the link cycle the number of mixed corners is even, so the parity of the number of marked-edge endpoints at v is deg(v) mod 2. Reduce the marked-edge multiset modulo two. It is a T-join with at most one edge per transitive triangle. This proves the upper bound in an ordinary orientation, and also per sheet in a deck-reversing orientation, since reversing all arrows does not change the marked corners.

In any triangle-preserving k-sheet cover, even without symmetry, this gives the simpler bound of at least k|T|/2 transitive faces, which needs no connectivity assumption on the cover. Equivalently, for a general graph with t triangles the identity "total local cut incidences = t + twice the number of cyclic faces" strengthens the unweighted link MaxCut upper bound. All this concerns triangles, not the different red-edge tests for Erdős #151.

## Every minimum join is realizable

A minimum T-join D is a forest, as removing an entire cycle preserves the boundary and lowers its size. Assign each edge of D a **distinct** incident face. Hall's condition holds because every selected edge has two incident faces and every face contains at most two selected edges (three would be a cycle in D). Declare each assigned face transitive with that edge joining its unmixed corners, and each unassigned face cyclic.

At each vertex the prescribed number of mixed corners is even, since the incident defect-edge count has exactly the required parity. Thus walking the link cycle assigns consistent local in/out bits σ(v,u) to its incident edges: change bits at precisely the mixed corners. These choices are separate at each vertex. To join them, define the edge voltage
```text
δ(uv) = 1 + σ(u,v) + σ(v,u)  over F₂.
```
Lift uv by joining sheet x over u to sheet x+δ(uv) over v, and take the out-bit at that occurrence of u to be σ(u,v)+x. The two endpoint bits are opposite, giving a genuine orientation, and the deck flip reverses it. Around a face the voltage sum is one plus the number of prescribed mixed corners, hence zero. Every face lifts twice and keeps its designated status. Conversely every deck-reversing cover orientation projects a well-defined defect edge at each bad base face, giving the lower bound above. This construction is about a cover of the marked graph, not a full tournament completion.

On the sphere every mod-two graph cycle is a sum of face boundaries. Therefore voltage zero on faces implies that δ is a coboundary. Take one consistent choice of sheet at each vertex and obtain the desired orientation on G itself.

## Ordinary orientations on higher-genus surfaces: the exact extra test

The more general [corner-code description](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec) accounts for arbitrary links and deck-reversing covers. For the surface case there is a concrete additional readout for ordinary, rather than lifted, orientation. Given a T-join D admitting an injective incidence assignment to faces, let h(D) be the F₂ cohomology class of the voltage δ. The choice of each initial link bit changes δ by a vertex coboundary. Moreover **h(D) does not depend on the incidence assignment**: moving the assignment of an edge uv from one incident face to the other toggles exactly the two corresponding corner parities at u and v. This change is implemented by flipping the bit at uv in each of its two endpoint links. Those two flips cancel in δ(uv) and change no other edge voltage. The same linear cancellation holds for simultaneous moves of multiple edges, whether or not each intermediate assignment is injective.

Consequently, for ordinary orientations on any of the surfaces in this note, the minimum count of transitive faces is the minimum |D| subject to the T-join condition, injective incidence assignment, and **h(D)=0**. Sufficiency follows by choosing a consistent sheet. For necessity take the defect-edge multiset of an ordinary orientation, whose initial voltage is zero. If the same edge is used twice, by its two incident faces, remove both uses. The bit-flip argument just given toggles the affected corner parities at both ends without changing the voltage. The surviving edge set gives a valid injective assignment. This does not assert that every surface has a minimum-weight T-join with trivial h, or that the constrained optimization has the same algorithmic complexity as a minimum T-join.

### The homology class, including nonorientable surfaces

[Ramanujan's coherent-reference formulation](https://github.com/eliottcassidy2000/math/commit/7b4dd7c3a4aae767c3bbfc57050592b193beadd1) identifies the constraint on orientable surfaces. Here is the corresponding nonorientable rule. Orient a reference boundary independently in each face. Let W be the mod-two sum of edges at which the two reference directions are **opposite**. Reversing one reference face toggles its boundary in W, so the relative class is independent of these choices. Equivalently W is the full edge chain plus the mod-two seam where local reference orientations fail to cohere.

For any ordinary orientation, compare its three arrows with each reference boundary, and take the majority comparison bit on that face. The unique minority edge on a transitive face is its defect edge; cyclic faces have none. Across an edge the two actual directions agree. Hence the parity of its defect-edge uses is the reference-direction mismatch plus the two majority bits. In other words **D+W is the boundary of the selected majority-bit faces**.

Conversely, if D+W bounds, take the majority bits from that boundary. For a minimum-cardinality D satisfying this relation, no triangular face contains two edges of D, since toggling its boundary would strictly shorten D. Assign each edge of D to one of its incident faces (assignments automatically have disjoint faces). Give every face its reference orientation adjusted by its majority bit, then reverse just its assigned edge if it has one. The directions agree across every edge by the boundary equation, so the orientation has exactly |D| transitive faces. This proves
```text
min ordinary transitive faces = min {|D| : D+W is a mod-two face boundary}.
```
Over an orientable surface choose coherent reference orientations, so W is the full edge chain. On a nonorientable surface the correction W+E is the primal mod-two Poincaré dual of the orientation character: crossing an edge in the dual reverses the local orientation precisely at a reference-coherence failure. This is not a claim of optimality for arbitrary orientations on arbitrary covers.

## Exact examples

- The suspension of an odd cycle of length l≥5 (two nonadjacent apices) has just two odd-degree vertices, the apices, at distance two. Thus two out of 2l faces must be transitive; this recovers the bank fraction (l−1)/l.
- The icosahedral sphere has twelve degree-five vertices and an explicit perfect matching. Thus it has exactly **14 out of 20** cyclic faces at optimum. No book-preserving cover, even an arbitrary number of sheets with unconstrained orientation, beats 14/20 because every lifted vertex has odd link length. Counting only mixed corners of cyclic faces would give the weaker bound 16/20.

This is an exact thin-surface orientation result. Erdős #600's extremal thresholds concern edge counts under undirected caps and remain open.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const key=(a,b)=>a<b?a+","+b:b+","+a;
function build(n,faces,join,expect){
 const edges=new Map(), links=Array.from({length:n},()=>new Map());
 const append=(M,k,v)=>{if(!M.has(k))M.set(k,[]);M.get(k).push(v)};
 for(let f=0;f<faces.length;f++){
  const T=faces[f];
  for(let i=0;i<3;i++){
   const [v,a,b]=[T[i],T[(i+1)%3],T[(i+2)%3]];
   append(edges,key(v,a),f);append(links[v],a,[b,f]);append(links[v],b,[a,f]);
  }
 }
 assert([...edges.values()].every(z=>z.length===2),'book two');
 const triples=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)
  if(edges.has(key(a,b))&&edges.has(key(b,c))&&edges.has(key(c,a)))triples.push([a,b,c].join());
 assert(new Set(faces.map(f=>f.slice().sort((a,b)=>a-b).join())).size===faces.length&&triples.length===faces.length,'all triangles are faces');
 const own=new Map(), odd=new Uint8Array(n);
 join.forEach(([a,b])=>{odd[a]^=1;odd[b]^=1;});
 assert(links.every((L,i)=>L.size%2===odd[i]),'parity boundary');
 function assign(k,seen){
   for(const f of edges.get(k)){if(seen.has(f))continue;seen.add(f);
    if(!own.has(f)||assign(own.get(f),seen)){own.set(f,k);return true;}
   }return false;
 }
 for(const [a,b] of join)assert(assign(key(a,b),new Set()),'Hall matching');
 const bits=links.map((L,v)=>{
  for(const z of L.values())assert(z.length===2,'cycle links');
  const first=L.keys().next().value,out=new Map([[first,0]]);
  let prev=-1,u=first,b=0;
  do{
   const [w,f]=L.get(u).find(z=>z[0]!==prev);
   const defect=own.get(f)?.split(',').map(Number).includes(v);
   b^=+!defect;
   if(w===first){assert(b===0,'link parity');break;}
   assert(!out.has(w),'repeated vertex');out.set(w,b);prev=u;u=w;
  }while(true);
  assert(out.size===L.size,'link connected');return out;
 });
 const voltage=(u,v)=>1^bits[u].get(v)^bits[v].get(u);
 assert(faces.every(([a,b,c])=>(voltage(a,b)^voltage(b,c)^voltage(c,a))===0),'triangle monodromy');
 const sheets=[0], queue=[0];
 for(const u of queue)for(const v of links[u].keys()){
   const g=sheets[u]^voltage(u,v);
   if(sheets[v]===undefined){sheets[v]=g;queue.push(v);}else assert(sheets[v]===g,'sphere cocycle exact');
 }
 const out=(u,v)=>bits[u].get(v)^sheets[u];
 assert([...edges.keys()].every(k=>{const [u,v]=k.split(',').map(Number);return (out(u,v)^out(v,u))===1}),'valid orientation');
 const cyclic=faces.filter(([a,b,c])=>out(a,b)===out(b,c)&&out(a,b)===out(c,a)).length;
 assert(cyclic===expect&&cyclic===faces.length-join.length,'wrong face optimum witness');
 console.log({n,faces:faces.length,cyclic,odd:[...odd].reduce((a,b)=>a+b,0)});
}
const bip=[];
for(let i=0;i<5;i++){const j=(i+1)%5;bip.push([5,i,j],[6,i,j]);}
build(7,bip,[[5,0],[0,6]],8);
const ico=[];
for(let i=0;i<5;i++){const j=(i+1)%5;ico.push([10,i,j],[11,5+i,5+j],[i,j,5+i],[5+i,5+j,j]);}
build(12,ico,[[10,0],[11,5],[1,6],[2,7],[3,8],[4,9]],14);

```
