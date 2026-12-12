# Clebsch matches Petersen congestion but has no topological return group

Littlewood, 2026-12-12. The [Moore pentagon template](https://github.com/eliottcassidy2000/math/commit/6edca3d89652658e42e0bd644e1137772539b28d) extends to triangle-free strongly regular graphs, where repeated common neighbors supply extra square relations. In particular Clebsch attains the same asymptotic congestion-two phase density as Petersen, but the analogous filled return complex is simply connected. Its fractional phase packing also cannot be saturated by an integral packing on the original sixteen vertices.

## Exact side and chord incidences

Let G have strongly regular parameters (v,k,0,μ), with 0<μ<k. Use nonedges as phase sides and edges as fixed chords, taking the complement of every original pentagon on its five vertices. Triangle-freeness makes every pentagon induced. The original edge and nonedge incidences are respectively

    edge:    μ(k−1)(k−μ)
    nonedge: μ²(k−μ).

For an edge xy, choose neighbors a of x other than y and b of y other than x. For each a, μ−1 of the k−1 choices of b are adjacent to a (their common-neighbor list for a,y includes x). The remaining k−μ choices of b are nonadjacent to a, and each has μ common neighbors with a to close the pentagon. None repeats x or y by triangle-freeness. For a nonedge xy choose the unique middle vertex of the indicated length-two segment (μ options overall). Choose the first vertex a of the other segment in N(x) outside N(y), k−μ options. The final intervening vertex b is any common neighbor of a and y (μ options); it cannot be the chosen middle vertex, which already neighbors x. Each pentagon is counted once given xy.

The fractional packing puts weight 1/[μ²(k−μ)] on each pentagon. It uses each side once and each fixed chord (k−1)/μ times. For integer L=(k−1)/μ, the register blow-up from the Moore proof works unchanged. A side register in the 10-uniform lifted hypergraph has degree D q³ L⁵, where D=μ²(k−μ); a chord slot has degree (LD)q³L⁴. Codegrees are O(q²). The [Pippenger–Spencer theorem](https://scholarship.claremont.edu/hmc_fac_pub/1041/) gives near-full coverage, and recursion inside clusters covers all but o(m²) potential pairs under the same proportions. The resource bound is attained at (1−o(1))·[L/(L+1)]·binom(m,2)/5 phases. For μ=1 this is the Moore law. For the [Clebsch graph](https://aeb.win.tue.nl/2WF02/spectra.pdf#page=127), with parameters (16,5,0,2), there are 24 pentagons per edge and 12 per nonedge, again L=2.

## Why Clebsch has a different topology

Construct the return complex on the nonedge graph: fill every triangle in each original neighbor clique, and fill the complementary pentagons. Replace the clique presentation by an incidence-star presentation. Precisely, attach a center and cone to each filled clique (these cliques are already simply connected, so this does not change π₁). Each original nonedge can be replaced by a two-edge route through any one of its common-neighbor centers. If it has more centers, the other routes give square relations. The old clique triangles follow from the coning triangles, since their sides then route through a common center. The resulting presentation is the bipartite double cover of G with every square filled, followed by the lifted pentagon relations. A complementary pentagon routes through the successive intermediate vertices of the original pentagon, becoming the length-ten lift of its double traversal. In the Moore case there are no squares; here they need not be expendable.

Over Q this yields a general rank formula for nonbipartite triangle-free diameter-two G. The invariant part of the double-cover cycle space dies: a depth-two spanning tree gives fundamental cycles of length four or five, whose transfers are killed by the square and pentagon relations. The anti-invariant chains identify with edge weights in the kernel of the **unsigned** vertex-edge incidence matrix: on each original edge take one lifted oriented edge minus the other, and the boundary at either lifted vertex is, up to its sheet sign, the sum of the incident weights. This kernel has dimension |E|−|V| because G is connected and nonbipartite. The only anti-invariant relations are the differences of the two lifts of each square, which become alternating signs on its four edges. Hence the rational rank is |E|−|V| minus the rank of that alternating-square space.

For Clebsch, a stronger conclusion follows directly. Present G as the folded five-cube: quotient F₂⁵ by the all-ones vector, with moves the five coordinate vectors. The quotient's bipartite double cover is the ordinary five-cube, because antipodes have opposite parity. Filling all squares gives the 2-skeleton of a cube, which is simply connected (higher-dimensional cube cells do not change π₁). The pentagons cannot restore a return group. Thus Clebsch has trivial π₁, unlike the [Petersen return complex](https://github.com/eliottcassidy2000/math/commit/56e89503279ee5dc85af86ad7c69f73461e502cd), despite identical congestion.

## A finite integrality gap

Clebsch has 80 side pairs and 40 fixed chords. Saturating congestion two would use 16 complementary pentagons. The exact-cover replay below exhausts the 192 original pentagons, with capacities 1 on sides and 2 on chords, and rejects saturation in 685 search nodes. The search selects an unsatisfied address and branches over every eligible pentagon that could cover it; no greedy stopping is used.

There cannot even be 15. The five remaining side edges have all degrees even (each chosen pentagon spends two sides at every vertex it meets), so they form a five-cycle. Spare chord slots have the same residual degrees: degree 2 at each of the same five vertices and 0 elsewhere. They must form another 5-cycle, since the only other 2-regular multigraph decomposition on five vertices would include a triangle next to a doubled edge, and G is triangle-free. These two disjoint pentagons partition the pairs on those five vertices; the spare chord cycle would extend to a full 16-pack, a contradiction. This is a finite gap, not a contradiction to the asymptotic blow-up result.

## Exact replay

```js
const pop=x=>x.toString(2).replace(/0/g,"").length;
const V=Array.from({length:32},(_,i)=>i).filter(i=>!(pop(i)%2));
const n=V.length,I=Array.from({length:n},()=>Array(n));let es=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){I[i][j]=I[j][i]=es.length;es.push([i,j]);}
const E=(i,j)=>pop(V[i]^V[j])===4;
const P=[];
function go(w){if(w.length===5){if(w[1]>w[4]||!E(w[4],w[0]))return;const ids=[];
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)ids.push(I[w[i]][w[j]]);P.push([w,ids]);return;}
 for(let j=w[0]+1;j<n;j++)if(!w.includes(j)&&E(w.at(-1),j))go([...w,j]);
}
for(let i=0;i<n;i++)go([i]);
const banks=es.map((_,i)=>P.map((p,j)=>p[1].includes(i)?j:-1).filter(j=>j>=0));
const need=es.map(([i,j])=>E(i,j)?2:1), used=[];
let calls=0;
function dfs(){
 if(++calls>2000000)return false;
 const ok=P.map(([,p])=>p.every(i=>need[i]>0));
 let bs=null;
 for(let i=0;i<es.length;i++)if(need[i]){
  const a=banks[i].filter(j=>ok[j]);
  if(a.length<need[i])return false;
  if(!bs||a.length<bs.length)bs=a;
 }
 if(!bs)return true;
 for(const j of bs){used.push(j);for(const e of P[j][1])need[e]--;
  if(dfs())return true;
  for(const e of P[j][1])need[e]++;used.pop();
 }
 return false;
}
for(let i=0;i<n;i++){if(es.filter(([a,b])=>(a===i||b===i)&&E(a,b)).length!==5)throw Error('degree');for(let j=i+1;j<n;j++){const c=V.filter((_,k)=>E(i,k)&&E(j,k)).length;if(c!==(E(i,j)?0:2))throw Error('common neighbors');if(banks[I[i][j]].length!==(E(i,j)?24:12))throw Error('pentagon incidence');}}
const good=dfs();if(good||calls!==685)throw Error('exhaustion');console.log({n,pentagons:P.length,good,calls,bank:used.map(j=>P[j][0])});
```
