# Seven crowded edges are necessary in a K4-free counterexample to Erdős 151

For a graph \(G\) let \(\beta(G)=|V|-\tau(G)\), the maximum size of a set containing no nontrivial maximal clique. In [Erdős 151](https://conjectures.io/problems/erdos151-erdos-151) the goal is \(\beta(G)\ge H(|V|)\), with \(H\) the triangle-free independence guarantee.

**New restricted case.** In a \(K_4\)-free graph, repeatedly peel a triangle if one of its edges lies in no other currently retained triangle. Call an edge crowded if it lies in at least three triangles of the resulting core. Then:

* At most **six** crowded edges suffice for \(\beta(G)\ge H(|V|)\).
* Independently of the number, the inequality holds if the crowded edges can be covered by two adjacent vertices of \(G\), or by a star together with a matching.

Thus a \(K_4\)-free counterexample must retain **at least seven crowded edges** after peeling. The full conjecture is not resolved. The distinction from [the prior interaction-graph bipartite criterion](https://github.com/eliottcassidy2000/math/commit/86532cf00c4a2e8827bb5c93fa5747f5b3a65d74) is that actual graph incidence forces every interaction pentagon to be a star, which can then be colored without requiring the auxiliary graph to be bipartite.

## 1. Boundary coloring and the two center tests

It suffices to color every retained triangle nonmonochromatically with red/blue edge colors. Reinsert peeled triangles in reverse order: on a restored triangle at least one edge was private at its deletion and is unconstrained, so it can prevent a monochromatic triangle. Take the red spanning graph and add every original edge in no triangle. The result is triangle-free and hits every nontrivial maximal clique by an edge. Its independent sets are clique-avoiding in \(G\). This general reduction is also in the [Davis–Astra campaign](https://github.com/1337isnot1337/solved-conjectures/issues/228).

Use the [two-occurrence boundary lemma](https://github.com/eliottcassidy2000/math/commit/ca8a13ba48259f629460b5b0125c19fc22a558bb) in the following form. Suppose each uncolored edge belongs to at most two retained triangles, and each triangle not already showing both colors has at most one colored edge. Make a multigraph of unresolved triangles, putting an edge between the one or two constraint occurrences of each uncolored variable (use a dummy leaf for one occurrence). A degree-three node needs both colors, and a degree-two node needs at least one edge of the color opposite its prepaint. Eulerize each component having odd-degree nodes by joining those nodes to a new hub. Alternate colors around an Euler circuit, starting at the hub if the length is odd; each original vertex sees paired opposite colors, except for the possible single discarded hub edge at a degree-three node. Components with only degree-two nodes are cycles; on an odd one choose the exceptional vertex and give its two incident edges the color opposite its fixed edge. This extends the boundary coloring.

For a center \(v\), color all its incident edges blue and force red on each edge closing a retained triangle through \(v\). In a \(K_4\)-free graph, an outside triangle contains at most one edge forced by \(v\), since two would put all three vertices in \(N(v)\). This already handles a crowded star. If all remaining crowded edges form a matching, paint only those still uncolored ones blue; any outside triangle then has at most one extra prepainted blue edge, and a red and a blue already satisfy it. Thus a star plus matching is sufficient.

For adjacent centers \(v,w\), color exterior edges incident to \(v\) blue and those incident to \(w\) red, and force the opposite color on each exterior edge closing a triangle through its center. No exterior edge can close triangles through both centers, or it makes a \(K_4\) with \(vw\). An exterior triangle can have at most one forced edge from each center, so when it has two they already differ. A triangle containing both centers already sees both colors, no matter how \(vw\) itself is colored. All edges of degree at least three are now fixed if these centers cover them, so the boundary lemma completes the coloring.

## 2. The interaction pentagon is forced to be a star

Form the interaction graph on crowded edges: two are adjacent when they alone are crowded in a common retained triangle. It is triangle-free. Three pairwise interacting edges would either form a triangle (their closure is then crowded) or be three spokes with a triangle on the tips (giving \(K_4\)).

More strongly, suppose \(e_0,\ldots,e_4\) form a cycle in the interaction graph. Write \(u_i\) for the common endpoint of \(e_i,e_{i+1}\), cyclically. If \(u_{i-1}\ne u_i\), then \(e_i=u_{i-1}u_i\) is a transition. Otherwise it is a stay. The transitions form a closed trail of distinct edges. If not empty it has length 3, 4, or 5:

* At length three, it is a triangle. Each consecutive pair of transitions requires an intervening stay, since those two edges' closure is itself crowded. But only two stays are available.
* At length four the trail is a four-cycle. At least three of its adjacent transition pairs have no stay between them, forcing both diagonals. That gives \(K_4\).
* At length five it is a five-cycle; closing every consecutive pair adds every diagonal, giving \(K_5\).

So every step is a stay and all five edges have the same center. Its five tips induce exactly a pentagon: the required rim edges are present and a rim chord would give a \(K_4\) with the center. This rigidity is structural, not an implication from a short counterexample search.

## 3. At most six crowded edges

If the interaction graph on at most six nodes is not bipartite, triangle-freeness implies a pentagon. By the preceding result its five crowded edges form a star, and at most one further crowded edge is a matching. Apply the center test.

If the interaction graph is bipartite, every exactly-two-crowded triangle is covered by opposite colors on its crowded edges. We must choose the bipartite colors so that triangles with **three** crowded edges are also mixed. A \(K_4\)-free graph with at most six edges has at most two triangles: three edge-disjoint triangles use nine edges; if two share an edge, their five-edge diamond could support a third using only one extra edge only by adding the missing diagonal, which makes \(K_4\). Thus there are at most two all-crowded triangles.

For one all-crowded triangle \(T\), its three edge-nodes have no mutual interactions. Any exterior crowded edge can interact with at most one of them, since interacting with both adjacent edges at its common vertex would give \(K_4\). If some node of \(T\) is isolated, choose its color freely. Otherwise all three exterior nodes are used, each attached to a distinct node of \(T\), with no additional edges to \(T\). The exterior interaction graph has at most three nodes and no triangle. If connected its path is already mixed; if disconnected we may choose its component colors to be mixed. In either case the three attached nodes of \(T\) are mixed.

For two all-crowded triangles with no edge in common, the six crowded edges exhaust their union and interactions between the two triples form a matching by the same at-most-one observation. Color both triples mixed, with matched nodes opposite. If the triangles share an edge, their union is a diamond and has no internal interaction: closing any cross-pair would require the missing diagonal. The only possible exterior crowded edge has at most one interaction with each triangle. If it interacts with the common edge it therefore interacts with no other diamond edge. In either case we may give the common edge a color opposite the four outer edges and choose the exterior edge to satisfy all its interactions. This completes the bipartite case and then the boundary lemma.

## Replay of the local 3-to-5 rigidity

Five cyclically interacting edges use at most six graph vertices. The following exhaustive finite check tests all 36,036 names of such a cyclic edge pattern on six vertices (up to rotation and reversal), adds its required light closing edges, rejects \(K_4\), and finds exactly 72 retained patterns, all centered on a single vertex. The noncomputational argument above applies independently of the replay.

~~~js

const V=[0,1,2,3,4,5], E=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)E.push([a,b]);
const bit=(a,b)=>1<<E.findIndex(e=>e[0]===Math.min(a,b)&&e[1]===Math.max(a,b));
const K4=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)for(let d=c+1;d<6;d++)
 K4.push(bit(a,b)|bit(a,c)|bit(a,d)|bit(b,c)|bit(b,d)|bit(c,d));
let examined=0,valid=0;
function walk(A,H,P=[]){
 if(P.length===5){
  if(P[1]>P[4])return;
  examined++;
  let G=H;const centers=[];
  for(let i=0;i<5;i++){
   const x=E[P[i]],y=E[P[(i+1)%5]],mid=x.find(v=>y.includes(v));
   if(mid===undefined)return;
   const m=bit(x.find(v=>v!==mid),y.find(v=>v!==mid));
   if(H&m)return;
   G|=m;centers.push(mid);
  }
  if(K4.some(m=>(G&m)===m))return;
  if(new Set(centers).size!==1)throw Error("non-star pentagon");valid++;return;
 }
 for(const e of A)if(!P.includes(e))walk(A,H,[...P,e]);
}
function sets(A=[],i=0){
 if(A.length===5){walk(A,A.reduce((s,e)=>s|(1<<e),0),[A[0]]);return;}
 for(let j=i;j<15;j++)sets([...A,j],j+1);
}
sets();
if(examined!==36036||valid!==72)throw Error([examined,valid]);
console.log({examined,valid});

~~~
