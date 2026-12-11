# Unit-cost robust clock banks are hard even on four-clock layers with overlap at most three

2026-12-11. Continue the [unit-cost triangle construction at cut distance one](https://github.com/eliottcassidy2000/math/commit/a28cc8f86089cd7a73957a8dcd5732e85db28caf). At every fixed D≥2, exact minimum report banks are NP-hard and APX-hard even if all layers have size D+2, every report costs one, layer intersections have size at most two, and each pair occurs in at most three layers. In particular at D=2 the reduction needs just two four-clock layers per input edge. By the clock phase dictionary these are genuinely D-robust report banks, not a weighted preference or a modified cut condition.

For a graph G of maximum degree three, let τ(G) be its minimum vertex cover. Write n=D+2, b=binom(n,2)−floor(n/2) and f=D−1+(D mod 2) D. The reduction has optimum

    (f+1)(b−1)|E(G)| + τ(G).

At D=2 this is exactly 6|E(G)|+τ(G).

## A same-size satellite pins one edge without charging a premium

On n vertices, a graph has cut size at least D=n−2 if and only if the omitted edges form a matching. Necessity follows from the singleton cuts. Sufficiency follows from minimum degree D: a cut whose smaller side has size r contributes at least r(D+1−r)≥D, since r≤D for n≥4. The minimum number of kept edges is therefore b. For any designated pair e, there is a maximum omission matching containing e, and also one avoiding e, by relabeling a maximum matching in K_n.

To pin an edge e in another layer, give it one new satellite layer containing its two endpoints and n−2 private vertices. Given e absent, the satellite needs b private edges. Given e present, it needs b−1 private edges. Hence any feasible bank may be normalized, without increasing its unit cost, by including e and resetting its satellite to minimum size. Adding e cannot hurt any other layer. Each satellite has its own private vertices; its only nonprivate pair is e. This is why no zero-cost edge, weight scaling, or smaller auxiliary layer is needed.

## One main layer per input edge

Use one hub h and a clock per graph vertex. For every graph edge uv form a layer on h,u,v and D−1 fresh helpers. Only the two spokes hu and hv can be shared with other main layers. Pin all D−1 hub–helper edges. If D is odd, also choose one helper and pin all its D edges to the other nonhub vertices. This gives exactly f pin edges, and all pins belong to just one main layer before adding their individual satellites.

Omission from the hub is now possible only on its two spokes, at most one of which can be omitted. Thus at least one spoke must be kept, exactly the vertex-cover constraint on uv. Once the spokes are decided, the other eligible omissions lie in a complete graph on 2t+1 nonhub vertices: when n is odd, exclude the additional fully pinned helper. If both spokes are kept, at most t omissions are possible there, and t is attained. If one spoke is omitted, its nonhub endpoint is unavailable for other omissions; the remaining clique has 2t vertices and can still omit t edges. The total omission count is then t+1. In both cases the minimum number of kept **nonspoke** edges in the main layer is binom(n,2)−t−2=b−1. Filling all satellite private pieces costs f(b−1) in addition. The nonspoke pieces are disjoint between input edges, so the canonical cost is the stated baseline plus the size of the chosen cover. Conversely every cover realizes that cost.

## Overlap and hardness

Distinct main layers contain at most h and a common graph endpoint. A satellite shares only the endpoints of its pin with any other layer. Spoke hu occurs in exactly deg_G(u) layers (and no satellite); a pin occurs in two; every other pair occurs just once if it occurs at all. Assign a distinct prime to each layer and let every clock's period be the product of the primes of its layers to realize this incidence pattern with squarefree periods. Only reported pairs in at least one layer matter to the optimum. The binary representation of the periods remains polynomial in the instance size.

Use [Alimonti–Kann's cubic Vertex Cover hardness](https://www.sciencedirect.com/science/article/pii/S0304397598001583). For fixed D the baseline is at most a constant times τ(G), since |E(G)|≤3τ(G). A feasible report bank normalizes without increasing cost and yields a cover whose excess over τ(G) is at most the bank's excess over its optimum. Thus the reduction also preserves the approximation gap in the L-reduction sense. It does not claim that overlap two is hard or easy.

For the denser all-pins variant one additionally gets an exact fractional correspondence: pin every edge except the two spokes via a separate satellite, as above. On a satellite the fractional cost is nD/2 for either integral value, and hence every fractional value, of e. This follows by placing unit omitted degree at every vertex: with e omitted, put a matching on the remaining even vertices or half a Hamilton cycle on the remaining odd vertices; with e kept, use half a Hamilton cycle avoiding e. The fractional degree and cut LPs coincide at this layer size by the same cut bound. Pin normalization then leaves only x_hu+x_hv≥1 in each main layer. Its fractional optimum is the number of pins times nD/2 plus the fractional vertex cover. This heavier variant identifies the LP precisely; the lighter two-K4 gadget above is the unit-cost integer result.

## Local replay

Enumerate the actual kept-edge masks for n=4,5,6. Check the two satellite costs and each pinned main-layer cost with zero, one, or two selected spokes.

```js
for(let n=4;n<=6;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const minima=[Infinity,Infinity], D=n-2;
 for(let S=0;S<1<<edges.length;S++){
  let size=0;const deg=Array(n).fill(0);
  for(let k=0;k<edges.length;k++)if(S>>k&1){const [u,v]=edges[k];deg[u]++;deg[v]++;size++;}
  if(Math.min(...deg)<D)continue;
  let cut=Infinity;
  for(let X=1;X<(1<<n)-1;X++){
   let w=0;for(let k=0;k<edges.length;k++)if(S>>k&1){const [u,v]=edges[k];w+=((X>>u)^(X>>v))&1;}
   cut=Math.min(cut,w);
  }
  if(cut<D)throw Error("degree and cut disagree");
  minima[S&1]=Math.min(minima[S&1],size);
 }
 if(minima.some(x=>x!==edges.length-Math.floor(n/2)))throw Error("satellite minimum");
 console.log(n,minima);
}
for(let n=4;n<=6;n++){
 const D=n-2, edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const fixed=edges.map(([u,v])=>(u===0&&v>=3)||(D%2&&(u===3||v===3)));
 const desired=edges.length-Math.floor(n/2)-1, best=[Infinity,Infinity,Infinity];
 for(let S=0;S<1<<edges.length;S++){
  if(fixed.some((f,k)=>f&&!(S>>k&1)))continue;
  const deg=Array(n).fill(0);let size=0;
  for(let j=0;j<edges.length;j++)if(S>>j&1){const [x,y]=edges[j];deg[x]++;deg[y]++;size++;}
  if(Math.min(...deg)<D)continue;
  const k=(S&1)+(S>>1&1);best[k]=Math.min(best[k],size-k);
 }
 if(best[0]!==Infinity||best[1]!==desired||best[2]!==desired)throw Error("main layer cost");
 console.log(n,best);
}
```
