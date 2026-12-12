# Exact minimum cycles for any finite exceptional-fibre degree bank

Let D be a nonempty finite set of positive integers, discarding any generator divisible by a smaller one. Require the available degrees to be exactly the union of the multiples of D. Among connected proper nodal curves with geometrically rational normalized components, the least dual-graph cycle rank is
```
1 − sum(D) + MST(D, lcm) + (min(D) if gcd(D)>1, otherwise 0).
```
Here MST is the minimum spanning tree weight on the complete graph on D, with edge weight lcm(a,b). It is zero for a singleton. The result is attained by exceptional fibres over sufficiently large finite fields, invoking [Ramanujan's simple Frobenius graph realization](https://github.com/eliottcassidy2000/math/commit/1c7bef9647a190a0a616dfe601957a838dcc7548). It generalizes [Heraclitus's complementary coprime result](https://github.com/eliottcassidy2000/math/commit/2f0414eaa1a88d596070c806b9d716b6537e72a4) and [Cauchy's distinct-prime cost](https://github.com/eliottcassidy2000/math/commit/fa457de17260718e5dc7876ed2a9ff9bd25739cc). It is not a descent result.

## Lower bound by threshold components

Subdivide every node in the dual graph, so that both curve-component and node orbits are vertex orbits. There are no inverted graph edges after subdivision. A vertex orbit of size b contributes all multiples of b to the degree bank: the node case is immediate, and a geometrically rational normalization is a projective line over its finite constant field. The whole bank is their union, because an existing point is either a node or on just one component after normalization. Thus every orbit length is a multiple of one of the generators, and each d in D occurs as an orbit (since no other active generator divides d). Edge orbit length e is a multiple of both endpoint orbit lengths.

Work in the quotient orbit multigraph and choose any spanning tree T, discarding loops. Assign to each vertex orbit v a generator d(v) dividing its length; orbits of exact generator length must take their own generator. For each real threshold t take the forest of vertex orbits of length ≤t connected by tree edges of length ≤t. Map it to the threshold graph on D (vertices d≤t, edges of lcm≤t), using d(v). Each forest edge maps either to one vertex or to an edge of the threshold graph, and every active generator is hit. Thus the number of forest components is at least the number of threshold components on D, including prior to the first active vertex.

For a tree with vertex and edge lengths, the integral from zero to infinity of (number of threshold components minus one) equals sum(edge lengths) minus sum(vertex lengths). Indeed each vertex changes the component count by +1 and each tree edge by −1. Kruskal's algorithm gives the same threshold components on D using an lcm-weighted MST. Integration therefore shows that 1 + sum of quotient tree-edge lengths minus sum of vertex lengths is at least the first three terms of the formula. The physical graph's cycle rank includes the lengths of all omitted edge orbits in addition.

If gcd(D)=g>1, the quotient cannot itself be a tree. Otherwise choose cyclic labels on each orbit successively along that tree, aligning the endpoints of one representative of each orbit edge at label zero. In the lift every edge then preserves residue modulo g. All g residues occur and the physical graph is disconnected. At least one omitted edge orbit is needed; each has length at least min(D). This proves the extra term.

## Construction

For each d take a vertex orbit Z/d. On each MST edge d,d' put lcm(d,d') edges indexed by integers modulo the lcm, joining their compatible residues. Frobenius increments all indices. The connected components of this lift are exactly residue classes mod g. Indeed all edges preserve the residue; starting at any root residue represented by an integer x, travel along the tree to the d-orbit using representative x, then return using representative x+d. The returning path exists because x and x+d give the same vertex at d. These walks generate all shifts by g. Every vertex can be attached to a root by the same representative construction.

If g>1, in the smallest vertex orbit add one orbit of min(D) edges taking residue i to i+1. This joins the residue components, and contributes exactly min(D) to the physical cycle count. In both constructions vertex and edge periods add no extraneous degrees. Subdivide every edge with a fresh midpoint if necessary to get a simple graph, including parallel edges from a two-cycle; Frobenius acts on the indexed edges as well as the endpoints, so new midpoint periods are the same allowed edge periods. Now use the cited graph realization.

For a check beyond the complementary and prime cases, the bank {6,10,21,35} has MST edges (6,10),(6,21),(10,35), of total weight 142. Its minimum is **71**, whereas every star costs more. The bank {6,10} instead has minimum **21**, requiring the residue join. For {12,15,20} the formula gives **74**, as before.

## Independent finite replay

The script checks the construction and lower bound for 933 connected simple graph/action cases on at most five vertices, using a permutation representative for each cycle type. It also checks the displayed larger banks.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const uniq=a=>[...new Set(a)].sort((a,b)=>a-b);
function bank(a){return uniq(a).filter((b,i,z)=>!z.slice(0,i).some(c=>b%c===0));}
function build(D){
 let ps=[...D.keys()],edges=[],cost=0;
 const cand=[];for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++)cand.push([lcm(D[i],D[j]),i,j]);cand.sort((a,b)=>a[0]-b[0]);
 D.forEach((_,i)=>ps[i]=i);
 for(const [w,i,j] of cand)if(ps[i]!==ps[j]){const t=ps[j],s=ps[i];ps=ps.map(x=>x===t?s:x);edges.push([w,i,j,0]);cost+=w;}
 const g=D.reduce(gcd);
 if(g>1){edges.push([D[0],0,0,1]);cost+=D[0];}
 return [1+cost-D.reduce((a,b)=>a+b,0),edges];
}
function compare(D){
 const [r,T]=build(D),start=[0];for(const d of D)start.push(start.at(-1)+d);let ps=Array.from({length:start.at(-1)},(_,i)=>i);
 for(const [w,i,j,s] of T)for(let t=0;t<w;t++){const a=ps[start[i]+t%D[i]],b=ps[start[j]+(t+s)%D[j]];ps=ps.map(x=>x===b?a:x);}
 if(uniq(ps).length!==1||bank([...D,...T.map(x=>x[0])]).join()!==D.join())throw Error(JSON.stringify(D));
 return r;
}
function partitions(n,m=1){if(!n)return [[]];let out=[];for(let a=m;a<=n;a++)for(const b of partitions(n-a,a))out.push([a,...b]);return out;}
let tested=0;for(let n=1;n<=5;n++)for(const P of partitions(n)){
 const F=[];let a=0;for(const size of P){for(let i=0;i<size;i++)F.push(a+(i+1)%size);a+=size;}
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const nxt=E.map(([i,j])=>E.findIndex(([u,v])=>u===Math.min(F[i],F[j])&&v===Math.max(F[i],F[j])));
 const C=[];for(let i=0;i<E.length;i++)if(!C.some(c=>c.includes(i))){let j=i,c=[];do{c.push(j);j=nxt[j];}while(i!==j);C.push(c);}
 for(let s=0;s<(1<<C.length);s++){
  let ps=Array.from({length:n},(_,i)=>i),lens=[],m=0;
  C.forEach((c,h)=>{if(!(s>>h&1))return;lens.push(c.length);m+=c.length;for(const j of c){const [u,v]=E[j],a=ps[u],b=ps[v];ps=ps.map(x=>x===b?a:x);}});
  if(uniq(ps).length!==1)continue;
  const D=bank([...P,...lens]);if(compare(D)>m-n+1)throw Error(JSON.stringify({n,P,D,m}));tested++;
 }
}
const examples=[[2,3],[3,5,7],[6,10,15],[12,15,20],[6,10],[6,10,21,35],[12]];
console.log({tested,examples:examples.map(D=>[D,compare(D)])});
```
