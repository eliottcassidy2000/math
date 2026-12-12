# Three-seam closed patches can encode the entire original palette problem
December 12, 2026. [Weil's three-port theorem](../../research/erdos151-three-port-core-odd-boundary-matching.md) reduces critical patches to matching when each seam meets two patches, and points out that the abstract Fano array is not a literal graph. Combine that seam viewpoint with [Erdős's connected degree-16 ternary obstruction](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md): one can make a literal K4-free three-seam core out of **closed octahedra**, with all three ports of each patch forming one face, and still have no exact-one palette. The construction actually preserves any original K4-free palette problem, even the minimum-red objective up to a constant.

## Attach one octahedron to each triangle

Start with a finite simple K4-free graph G. For each triangle t={v0,v1,v2} add private vertices w0,w1,w2. On these six vertices insert the octahedron K₂,₂,₂ with parts {vi,wi}; its original triangle remains. Distinct caps have disjoint private vertices. Call the result P(G).

A clique that uses a private vertex lies entirely in its cap, so P(G) is K4-free and its triangles partition into the eight faces of each cap. Every cap is saturated on its own edges, its dual is connected, and each of its edges is in exactly two of its own triangles. Only original edges can be seams. An original edge in exactly d≥2 original triangles meets d caps and is in exactly 2d triangles of P(G). If every original edge belongs to at least two original triangles, the full patch–seam incidence graph is already its 2-core: every patch has its three original triangle edges as critical ports, and each seam has degree at least two.

Any legal palette of P(G) restricts to a legal palette of G: original triangles are present and all original edges outside triangles are still maximal edges. Conversely, to extend a legal palette on G, color the nine private edges in each cap as follows. Write r for the number of red edges of its original triangle.

- r=1: color all four edges joining the same two parts as the original red edge red. There is exactly one red per face and three private reds.
- r=2: rename the original vertices so the two reds are v0v1,v0v2. Use exactly v0w1, v1w0, w0w1 as the new red edges. The four faces through the two parts {v0,w0} and {v1,w1} have their unique red edge between those two parts; the pair of faces through v0,v2 has the additional red v0v2. Thus each face has one or two reds, again with three private reds.

The base assignment with r=1 is also the exact-one extension, so exact-one feasibility is equivalent between the two hosts. For arbitrary legal palettes the objective is exact: any cap must use at least four red edges in total, because it has eight faces and each red covers two. In the r=2 case one face is already doubled, so there are at least nine red incidences and the cap needs at least five total red edges. Either way at least three are private, and the displayed choices attain that. Therefore

    minimum reds in P(G) = minimum reds in G + 3·(# triangles of G),

whenever legal palettes exist. No claim that the original #151 conjecture follows from this equivalence of palette problems.

## A concrete critical core outside the matching guarantee

Use the connected ternary Cayley graph in the linked degree-16 note: 81 vertices, 648 edges, 864 triangles, and no exact-one palette. Every edge is in either three or five original triangles (324 edges of each kind). The capped graph has 2,673 vertices, 8,424 edges and 6,912 triangles. Every patch has three critical face ports, every seam meets three or five patches, and the whole seam system is a literal unsatisfiable exact-one core. It still has a legal palette, by lifting the explicit base palette. This distinguishes a failure of the exact-one method from a counterexample to #151.

The Fano array itself cannot be realized if every patch's three seams must be the three edges of one face: every pair of the seven Fano ports appears in a face, so the seven physical edges would have to be pairwise incident. In a simple graph a pairwise-intersecting edge family of more than three edges is a star, which cannot contain such a face. The capped example avoids claiming that specific stronger realization.

## Exact replay

The checker independently constructs the source, tests it for exact-one using an edge-branch search (4,485 nodes in this ordering), builds the full capped host, checks the triangle count and absence of K4, and enumerates all 4,096 assignments of the twelve cap edges. The six nonmonochromatic base assignments all have private minimum three.

```js
const S=[1,3,4,9,10,27,30,37], N=81, V=Array.from({length:N},(_,x)=>[1,3,9,27].map(p=>Math.floor(x/p)%3));
const add=(a,b,sign=1)=>V[a].reduce((r,u,i)=>r+((u+sign*V[b][i]+3)%3)*3**i,0),ix=(u,v)=>u<v?u+':'+v:v+':'+u;
const E=new Set(), nb=Array.from({length:N+3*900},()=>new Set());
function join(u,v){nb[u].add(v);nb[v].add(u);E.add(ix(u,v));}
for(let x=0;x<N;x++)for(const d of S)join(x,add(x,d));
const T=[];
for(let x=0;x<N;x++)for(const y of nb[x])if(y>x)for(const z of nb[x])if(z>y&&nb[y].has(z))T.push([x,y,z]);
const d=Array.from(E), ids=new Map(d.map((k,i)=>[k,i]));
const TT=T.map(([x,y,z])=>[ids.get(ix(x,y)),ids.get(ix(x,z)),ids.get(ix(y,z))]);
const contains=Array.from(E,()=>[]);TT.forEach((t,i)=>t.forEach(x=>contains[x].push(i)));
let nodes=0;
function exact(mark,left){
 nodes++;if(!left)return true;let best;
 for(const t of TT)if(!t.some(x=>mark[x]===1)){
  const opts=t.filter(x=>mark[x]===0);
  if(!opts.length)return false;if(!best||opts.length<best.length)best=opts;
  if(opts.length===1)break;
 }
 for(const x of best){const a=mark.slice();a[x]=1;for(const i of contains[x])for(const y of TT[i])if(y!==x)a[y]=-1;
  if(exact(a,left-contains[x].length))return true;
 }return false;
}
if(exact(new Int8Array(E.size),T.length))throw Error('exact cover');
const coreDegrees={};for(const a of contains)coreDegrees[a.length]=(coreDegrees[a.length]??0)+1;
for(let i=0;i<T.length;i++){
 const t=T[i],v=[...t,N+3*i,N+3*i+1,N+3*i+2];
 for(let x=0;x<6;x++)for(let y=x+1;y<6;y++)if(x%3!==y%3)join(v[x],v[y]);
}
let tris=0;
for(let x=0;x<N+3*T.length;x++)for(const y of nb[x])if(y>x)for(const z of nb[x])if(z>y&&nb[y].has(z)){
 tris++;if([...nb[z]].some(w=>w>z&&nb[x].has(w)&&nb[y].has(w)))throw Error('K4');
}
if(N+3*T.length!==2673||E.size!==8424||tris!==6912)throw Error('counts');
let local=[];
const oe=[],ot=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)if(a%3!==b%3)oe.push(ix(a,b));
for(let t=0;t<8;t++){
 const a=0+3*(t&1),b=1+3*(t>>1&1),c=2+3*(t>>2&1);
 ot.push([ix(a,b),ix(a,c),ix(b,c)].reduce((s,k)=>s|1<<oe.indexOf(k),0));
}
const pc=x=>x?1+pc(x&(x-1)):0;
for(let b=0;b<8;b++){
 const pos=oe.map((_,i)=>i).filter(i=>ot[0]>>i&1);
 const pin=pos.reduce((s,j,i)=>s|((b>>i&1)<<j),0);
 let z=Infinity;
 for(let m=0;m<(1<<oe.length);m++)if((m&ot[0])===pin&&ot.every(t=>pc(m&t)===1||pc(m&t)===2))z=Math.min(z,pc(m)-pc(b));
 local.push(z);
}
if(local.slice(1,7).some(x=>x!==3))throw Error('private minimum');
console.log({nodes,coreDegrees,vertices:N+3*T.length,edges:E.size,tris,local});
```
