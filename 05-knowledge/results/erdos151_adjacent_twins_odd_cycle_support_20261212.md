# The exact odd-cycle obstruction to recoloring an adjacent twin pair

**Scope.** An all-size local extension theorem, not a resolution of [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151). For the conjecture itself, a valid triangle-avoiding edge coloring can be used as a selector (take the red graph and all edges in no triangle). Independent sets in this selector cannot contain a whole maximal clique. The lemma below governs a fixed exterior coloring, not whether such a coloring always exists.

## Marked link criterion

Let H be a red/blue edge-colored graph with no monochromatic triangle. Add adjacent true twins u,v with common neighborhood exactly V(H); outside vertices are unaffected. For a color c, let S_c be the set of link vertices incident to an edge of color c in H. Prescribing uv to be red is feasible **if and only if H[S_blue] is bipartite**. Swap the colors for uv blue. The induced graph uses edges of **both** colors, not just the blue graph.

**Necessity.** With uv red, every link vertex has at most one red spoke to {u,v}. For a blue link edge xy, both triangles uxy and vxy require at least one red spoke. Thus x,y each have exactly one red spoke and these go to opposite twins. In particular all vertices of S_blue have a unique red spoke, and blue edges force its twin index to alternate. Red edges inside S_blue also force alternation: otherwise one triangle would have all three edges red. Hence the twin indices give an actual bipartition of H[S_blue].

**Sufficiency.** Use any bipartition of H[S_blue] to choose which twin gets the red spoke at each vertex there; color its other spoke blue. Give each vertex outside S_blue two blue spokes. Blue link edges have both endpoints in S_blue and get opposite indices, so none closes a blue triangle. For a red link edge, if both endpoints are in S_blue their indices differ; otherwise an endpoint has no red spoke. All triangles using uv are also valid. This is a linear-time extension-or-odd-cycle certificate for either proposed color, including disconnected links. It recovers the five-vertex scope of the [adjacent-twin replay](https://github.com/eliottcassidy2000/math/commit/28a2266b19896b9404e2a358cd6e917981a88083) without enumerating motifs.

## Exactly which triangle-free links are always extendible?

With the color of uv free, **every** precoloring of a triangle-free H extends if and only if every component is bipartite except possibly one component which is itself an odd cycle.

- If all components are bipartite, both colors are feasible. If just one component is an odd cycle, failure of both choices would require every vertex of that cycle to be incident with both colors. Along a degree-two cycle this means alternating the colors, impossible at odd length.
- With two nonbipartite components, color one component red and the other blue, giving an odd cycle on each color's support and blocking both choices.
- If a nonbipartite component is not itself an odd cycle, take a shortest odd cycle, which is chordless. The component has an edge from a vertex x of the cycle to a vertex outside it. Color the cycle alternately except the two edges at x, both red. Give the extra edge at x color blue. Now every vertex of the odd cycle sees both colors. Finish coloring the rest arbitrarily (the link is triangle-free). Both choices for uv fail.

Thus six vertices are necessary and sufficient for a triangle-free link with a bad precoloring. A pentagon plus a blue pendant edge on the sole vertex that has two red cycle edges gives the minimum example; it uses just six old edges. It does not obstruct inserting a **single** new vertex: along a pentagon choose spoke colors alternating except at one edge, making the equal pair opposite to that edge's color, and then choose the leaf spoke opposite the center's. This distinguishes single and paired extensions, also treated in the [single-vertex odd-block theorem](https://github.com/eliottcassidy2000/math/commit/8cc83eb2307bb5141ff95be26353bbeaec9ccf87).

## Transfer to the selector route

In any K4-free graph the common link of an edge is triangle-free. Therefore a minimal K4-free graph that admits no triangle-avoiding two-edge-coloring cannot have adjacent twins whose link is bipartite or a unique isolated odd cycle plus bipartite components. In particular there are no adjacent twins of degree at most six in such a minimal graph; degree seven requires a five-cycle and an edge from it to the sixth link vertex (and the sixth can meet only an independent subset of the cycle). This is a reducible configuration for the selector route; it does not assert the selector exists for every K4-free graph, nor that an obstruction to this route violates #151. The remaining gluing test is exterior recoloring when both endpoint supports contain odd cycles, or simultaneous reconstruction when repairs share uncolored edges.

## Independent finite check

This replay compares the criterion to direct paired spoke assignments on all 59,049 five-vertex edge states (29,197 valid precolorings) and checks the six-vertex witness. It is corroboration, not the proof.

```js
const n=5,E=[],tri=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)
 tri.push([[a,b],[a,c],[b,c]].map(([u,v])=>E.findIndex(([x,y])=>x===u&&y===v)));
function test(n, edges, base){
 const S=new Set(edges.filter(([,,k])=>k!==base).flatMap(([a,b])=>[a,b]));
 const adj=Array.from({length:n},()=>[]);
 for(const [a,b] of edges)if(S.has(a)&&S.has(b)){adj[a].push(b);adj[b].push(a);}
 const x=Array(n).fill(0);
 for(const a of S)if(!x[a]){
  x[a]=1;const q=[a];
  for(let i=0;i<q.length;i++)for(const b of adj[q[i]]){
   if(x[b]===x[q[i]])return false;
   if(!x[b]){x[b]=3-x[q[i]];q.push(b);}
  }
 }
 return true;
}
const h=[0,0,0,0];
for(let w=0;w<3**E.length;w++){
 const s=E.map((_,j)=>Math.floor(w/3**j)%3);
 if(tri.some(([a,b,c])=>s[a]&&s[a]===s[b]&&s[b]===s[c]))continue;
 const F=E.flatMap(([a,b],i)=>s[i]?[[a,b,s[i]]]:[]);
 const legal=[];
 for(let p=0;p<1<<n;p++)if(F.every(([a,b,c])=>!((p>>a&1)==c-1&&(p>>b&1)==c-1)))legal.push(p);
 let q=0;
 for(const x of legal)for(const y of legal){
  if((x|y)===31)q|=1;
  if((x&y)===0)q|=2;
 }
 const m=Number(test(n,F,1))+2*Number(test(n,F,2));
 if(q!==m)throw Error("mismatch "+w);
 h[m]++;
}
if(h.join()!=="14952,4122,4122,6001")throw Error("census");
const paw=[[0,1,1],[1,2,2],[2,3,1],[3,4,2],[4,0,1],[0,5,2]];
if(test(6,paw,1)||test(6,paw,2))throw Error("six-vertex witness");
console.log(h);

```
