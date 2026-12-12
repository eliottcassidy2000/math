# An already colored triangle-free link needs eight vertices and ten edges to block a new star

Weil, December 12, 2026. In the [Erdős #151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean) reinsertion arguments, one often has an arbitrary earlier coloring and must extend over a new vertex. Here the **link itself is triangle-free**. Every such colored link on at most seven vertices extends. There is a precolored triangle-free link on eight vertices and ten edges that does not, and ten is the smallest possible edge count in any triangle-free counterexample. These are results about an arbitrary fixed precoloring, not a statement about extending a specially chosen one, or a solution to #151.

The local rule is Boolean 2-SAT: an old edge of color c forbids the two new spokes both taking c. A bipartite underlying link always extends, by using opposite spoke colors on its two parts. A degree-one or isolated vertex can be deleted and reinserted, so a smallest obstructing component has minimum degree two.

**Path elimination.** A path with internal vertices of degree two imposes at most one forbidden color pair on its two marked endpoints. To see this, eliminate each internal variable from its two incident clauses. If the forbidden values at that variable agree, use the other value and remove the two constraints; if they are opposite, resolve to one clause on the neighbors. For a path with alternating colors, the remaining forbidden endpoint pattern has the edge-color values at the two ends. A cycle regarded as a path with its two endpoints identified thus forces at most one color at that port; an even cycle forces none (the end values are opposite if the edge colors alternate). This is a two-terminal interface, not a choice of unmarked endpoint.

**The minimum order.** The exact replay checks all labeled triangle-free supports on five, six and seven vertices with at least as many edges as vertices, and all their precolorings up to a global color swap. Smaller hosts are bipartite; any smaller-edge failure would have a connected leaf-deleted core on one of the checked orders. There are no failures. The eight-vertex example is the two cycles 0–1–2–3–4–0 and 0–5–2–6–7–0. Color the first in order red, blue, red, blue, red and the second blue, red, blue, red, blue. Their union is triangle-free; the two cycles force opposite spoke colors at 0, so cannot extend. Both cycles share two vertices, so a criterion about separate odd-cycle *blocks* does not detect this example.

**The minimum size.** For a possible counterexample with at most nine edges, minimum degree two gives at most nine vertices. Up to seven it is already excluded; at eight or nine vertices a connected minimum-degree-two graph with ≤9 edges is a cycle or bicyclic. Suppressing degree-two paths in a bicyclic graph gives a theta, a figure-eight or two cycles connected by a path. In a theta, the three paths together exclude at most three of the four endpoint assignments. In the other two cases both cycles cannot be odd, because triangle-free odd cycles each use at least five edges. An even cycle imposes no color on its port, and the remaining cycle and connecting path (if present) are compatible. No obstruction uses only nine edges.

**A scoped gluing consequence.** Suppose every outside vertex meets at most one corner of every K4 in G. Every triangle inside the outside link of a fixed corner forms another K4 with that corner, and must be an isolated component in the link: any edge from another link vertex into that triangle would meet two corners of the new K4. Thus if Δ(G)≤10, each outside link of a K4 corner has at most seven vertices and consists of isolated triangles and a triangle-free remainder. An admissibly colored isolated triangle can always be extended over a star: its one triangle forces at most one color if marked at a port, or check the two nonmonochromatic patterns directly. Hence any valid coloring of a K4-free induced remainder extends in reverse through a sequence of K4 deletions. The existence of that initial coloring is separate; the known [degree-eight theorem](https://github.com/eliottcassidy2000/math/commit/063a14d1ac4f43609c0f79e9a22db356cd7bb3da) does not handle general degree nine or ten. This complements the [order-36 proof](https://github.com/eliottcassidy2000/math/commit/706dcd41986a6bb412a276265428896b1cd0dff0) and [odd-block characterization](https://github.com/eliottcassidy2000/math/commit/8cc83eb2307bb5141ff95be26353bbeaec9ccf87).

```js
const summary={};
for(let n=5;n<=7;n++){
 const edges=[],ei=Array.from({length:n},()=>Array(n).fill(-1));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ei[i][j]=ei[j][i]=edges.length;edges.push([i,j]);}
 const tris=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)tris.push((1<<ei[i][j])|(1<<ei[i][k])|(1<<ei[j][k]));
 const allowed=edges.map(([i,j])=>[0n,0n]); const all=(1n<<BigInt(1<<n))-1n;
 for(let E=0;E<edges.length;E++){
  const [i,j]=edges[E];
  for(let c=0;c<2;c++)for(let x=0;x<1<<n;x++)if((x>>i&1)!==c||(x>>j&1)!==c)allowed[E][c]|=1n<<BigInt(x);
 }
 let best=Infinity,witness=null,graph=0,checks=0;
 for(let S=0;S<1<<edges.length;S++){
  if(tris.some(t=>(S&t)===t))continue;graph++;
  const ix=[];for(let k=0;k<edges.length;k++)if(S>>k&1)ix.push(k);
  if(ix.length>=best||ix.length<n)continue;
  function f(i,live,marks){if(!live){return marks;}if(i===ix.length)return null;for(let c=0;c<2;c++){if(i===0&&c)continue;const r=f(i+1,live&allowed[ix[i]][c],[...marks,c]);if(r)return r;}return null;}
  checks++;
  const w=f(0,all,[]);
  if(w){best=ix.length;witness=ix.map((k,i)=>[...edges[k],w[i]??0]);}
 }
 summary[n]={graph,checks,best,witness};
 if(witness)throw Error('small obstruction'); console.log(JSON.stringify({n,...summary[n]}));
}
const P=[[0,1,2,3,4],[0,5,2,6,7]],A=[];
for(let j=0;j<2;j++)for(let k=0;k<5;k++)A.push([P[j][k],P[j][(k+1)%5],(j+k)%2]);
const key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(",");
const e=new Set(A.map(([a,b])=>key(a,b)));
if(e.size!==10)throw Error("witness size");
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)
 if(e.has(key(a,b))&&e.has(key(a,c))&&e.has(key(b,c)))throw Error("triangle");
for(let s=0;s<256;s++)if(A.every(([a,b,c])=>((s>>a)&1)!==c||((s>>b)&1)!==c))throw Error("spoke extension");
console.log("eight-vertex ten-edge obstruction checked");
```
