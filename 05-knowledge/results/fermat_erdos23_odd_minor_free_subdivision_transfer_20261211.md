# Odd-circuit packing transfers the sharp weighted odd-girth bound to subdivided signed cores

Replace every edge of a finite loopless hub multigraph by a path with private interior vertices. Give the physical vertices nonnegative weights of total mass \(W\) and each edge \(xy\) cost \(w_xw_y\). Let \(g\) be the actual odd girth of the physical graph. Mark a hub edge odd iff its physical path length is odd.

**Theorem.** If every hub path has length at least two and the signed hub graph has no odd-\(K_5\) minor, the weighted bipartization cost is at most \(W^2/g^2\). In particular this covers every subdivision of a \(K_5\)-minor-free hub graph with at least one new vertex on every edge, including nonplanar cores such as \(K_{3,3}\). There is no common-length requirement. If the minimum path length is at least three, equality at positive cost requires uniform weights on a single shortest odd cycle and no weight elsewhere. The constant is sharp. The theorem does not assert [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23) for an unsubdivided odd-\(K_5\)-minor-free graph.

This extends [Euclid's routing and planar cases](https://app.slack.com/archives/C0CR5PHT4LR/p1796971398384289), and gives a second route to the [three-hub bound](fermat_erdos23_triangular_path_bundles_weighted_bound_20261211.md). The integrality input is [Guenin's characterization of weakly bipartite signed graphs](https://www.sciencedirect.com/science/article/pii/S0095895601920519), not an assumption of integral cycle **packing**.

## The transfer

Charge a hub edge \(e\) its cheapest physical edge cost \(c_e\). For fixed hub colors, a path with the right parity can be all bichromatic and one with the wrong parity can be repaired by paying precisely its cheapest edge; the paths are otherwise independent. Hence the physical optimum is the minimum cost of hitting all odd signed circuits in the core. Indeed a set hitting those circuits leaves a satisfiable parity system (solve colors from a spanning tree), and the violations of any fixed coloring necessarily hit the odd circuits. An odd core circuit, including a two-edge circuit of opposite-parity parallel edges, lifts to a simple physical odd cycle. In the reverse direction any physical simple cycle traverses each private path that it enters, so the least lifted odd length is exactly \(g\).

Let \(\tau_f\) be the maximum **fractional** packing of odd signed circuits at capacities \(c_e\). By LP duality it is the fractional hitting optimum. Guenin's theorem gives integral **cover** polyhedron if the signed core has no odd-\(K_5\) minor, so in this case \(\tau_f\) is exactly the physical optimum. The ordinary \(K_5\)-minor-free hypothesis is a sufficient special case since forgetting the signs of a signed minor leaves ordinary minor operations.

For any positive packing of mass \(\tau_f\) normalize all physical weights by \(\sqrt{\tau_f}\) and sample a packed cycle according to its proportional weight. Write \(p_v,p_e\) for the probabilities of including a physical vertex or edge (all edges on a single private path have that path's probability). Give vertex \(v\) the temporary mass \(w_v/p_v\) whenever it appears, with \(w_v\) now the normalized original mass. The expected total temporary mass is at most \(W/\sqrt{\tau_f}\). On each used edge \(uv\), normalized capacity gives \(w_uw_v\ge p_e\), so the temporary product is at least \(p_e/(p_up_v)\). If the edge has a private interior endpoint, that endpoint's inclusion probability equals \(p_e\). Thus the product is at least 1 when all paths have length at least two. Multiplying around the sampled cycle and applying AM–GM gives temporary mass at least its length, which is at least \(g\). Taking expectations proves \(\tau_f\le W^2/g^2\).

If all paths have length at least three, each path has an edge with two private endpoints. Any positive path probability \(p_e<1\) would give temporary product strictly greater than 1 on that edge and make the expectation strict. At equality every positively packed path is therefore used by every packed circuit, forcing one cycle. It has length \(g\), all its vertex masses are equal by AM–GM, and no weight can lie outside it. With length-two paths there may be mass splitting between parallel paths; this argument does not classify equality there.

## Unit-length edges have a measurable penalty

The same proof works with some direct hub edges. For a fixed normalized fractional packing distribution let
\[
 \Delta=\sum_{e=uv:\ p_e>0} p_e
          \left[\log\frac{p_up_v}{p_e}\right]_+ .
\]
This involves **only** the direct hub edges: the summand vanishes on any edge with a private endpoint. On a sampled cycle of length \(\ell\), the product argument gives temporary mass at least \(\ell e^{-D_C/(2\ell)}\), where \(D_C\) is the sum of the positive log deficits along that cycle. Convexity of the perspective \((\ell,D)\mapsto\ell e^{-D/(2\ell)}\) yields
\[
 \frac W{\sqrt{\tau_f}}\ge \mathbb E\ell\,
       e^{-\Delta/(2\mathbb E\ell)}
 \ge g e^{-\Delta/(2g)}.
\]
The last inequality uses monotonicity in \(\ell\) for \(\Delta\ge0\). Thus a direct edge need not cost any factor: a packing for which \(p_e\ge p_up_v\) on such edges still gives the sharp bound whenever the fractional cover is exact. In general this gives the quantitative bound \(\tau_f\le e^{\Delta/g}W^2/g^2\). It is a condition on an actual packing, not an assertion that suitable packings always exist in the unit-length case.

The replay uses independently computed odd girth in the double cover and exact hub-color minimization for 600 integer-weight boards, with independently chosen lengths 2 through 6 on planar cores. The proof, not the replay, gives the signed-minor extension and the direct-edge criterion.

~~~js
let state=321;function next(m){state^=state<<13;state^=state>>>17;state^=state<<5;return (state>>>0)%m;}
const K4=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)K4.push([i,j]);
const grid=[];for(let i=0;i<9;i++){if(i%3<2)grid.push([i,i+1]);if(i<6)grid.push([i,i+3]);}
function odd(n,E){
 const A=Array.from({length:2*n},()=>[]);for(const[u,v]of E){A[u].push(v+n);A[v+n].push(u);A[u+n].push(v);A[v].push(u+n);}
 let best=Infinity;
 for(let i=0;i<n;i++){
  const d=Array(2*n).fill(Infinity),q=[i];d[i]=0;
  for(const u of q){if(u===i+n)break;for(const v of A[u])if(!isFinite(d[v])){d[v]=d[u]+1;q.push(v);}}
  best=Math.min(best,d[i+n]);
 }return best;
}
let cases=0,nonbip=0;
for(const [n,edges] of [[4,K4],[9,grid]])for(let t=0;t<300;t++){
 const W=Array.from({length:n},()=>next(19)),E=[],constraints=[];
 for(const [u,v] of edges){
  const l=2+next(5),V=[u,...Array.from({length:l-1},()=>W.push(next(19))-1),v];
  let c=Infinity;for(let i=1;i<V.length;i++){E.push([V[i-1],V[i]]);c=Math.min(c,W[V[i-1]]*W[V[i]]);}
  constraints.push([u,v,l%2,c]);
 }
 let cut=Infinity;
 for(let i=0;i<1<<(n-1);i++){
  let cost=0;for(const[u,v,a,c]of constraints)if(((i>>u^i>>v)&1)!==a)cost+=c;
  cut=Math.min(cut,cost);
 }
 const g=odd(W.length,E),mass=W.reduce((a,b)=>a+b,0);
 if(Number.isFinite(g)){nonbip++;if(cut*g*g>mass*mass)throw Error("cut");}
 else if(cut)throw Error("bipartite");
 cases++;
}
text({cases,nonbip});
~~~
