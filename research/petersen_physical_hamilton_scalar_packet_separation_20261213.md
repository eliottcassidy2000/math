# The Petersen fifteen: physical Hamilton cycles versus five scalar packets

**Atlas intake.** [Curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) keeps degree, girth and curvature separate. [Rooted size change](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) asks for the actual fibers. The [F₄ triality](../05-knowledge/results/petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md) and [Ogg/torsion cards](../05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md) identify the marks with F₄² minus zero; these cards do not equate the arithmetic partitions. [Ramanujan's determinant dictionary](ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md) specifies the physical edges det(u,v)=1.

**Three operations at fifteen.** The scalar multiplication x→ωx gives five triangles inside the five 3-element projective fibers if its steps are treated as edges. None of those edges is physical (their determinant is zero). A fixed pentagon upstairs using the physical matching on each successive pair of fibers instead gives 5+10: composing five reciprocal sheet maps gives a↦c/a, which fixes exactly one sheet and swaps the other two. The genuine physical Hamilton cycles are a third operation, taking a nonuniform itinerary through the five fibers rather than repeating one fixed itinerary.

**Exact census.** The physical graph has 160 undirected Hamilton cycles. The determinant-preserving semilinear action of order 120 partitions them into 120 asymmetric cycles and 40 with stabilizer C₃. In the first class a cycle crosses eight unordered pairs of fibers with positive counts [1,1,1,2,2,2,3,3]. In the second it crosses nine, with counts [1,1,1,2,2,2,2,2,2]. Both types leave a physical 3+12 complement, never another 15-cycle. The recorded complement triangle is a Petersen star, not a scalar packet. The order-three symmetries of the 40 cycles cannot be global scalar triality: scalars change a nonzero determinant by a nontrivial square. Thus “every fifth step” is not a route to the five original packets for a physical Hamilton cycle. The following replay fixes one vertex and one direction to avoid overcounting and checks the full incidence data.

**Why five physical triangles are impossible, without a search.** In the line graph of a cubic triangle-free graph the triangles are stars at the original vertices. To cover its edges by disjoint stars is to select exactly one endpoint on every original edge, i.e. a bipartition. Petersen is not bipartite. More sharply, any disjoint family of physical triangles is indexed by an independent set in Petersen, so at most four fit: in KG(5,2), pairwise intersecting pairs either all share an element (at most four) or form one triangle of three pairs. Four are attained by the first case. This explains why the fifteen marks support five torsion pairings but not five physical stars with those incidences.

**Arithmetic boundary.** A scalar-invariant coloring is constant on each 3-packet, so neither Ogg's (6,5,4) nor Mazur's (5,6,4) sizes can be scalar-invariant. A physical Hamilton-cycle-invariant coloring would have to be constant on all fifteen. The separate curvature counts are an orbit analogy: duality exchanges two planar tiling types and fixes one; positive curvature gives two dual pairs and one fixed type. It does not turn one adjacency rule into another or identify unrooted Hamilton-spine fibers with geometry.

```js
const mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&4)a^=7;}return z;};
const V=[[1,0],...[0,1,2,3].map(t=>[t,1])].flatMap(p=>[1,2,3].map(a=>p.map(b=>mul(a,b))));
const E=(i,j)=>(mul(V[i][0],V[j][1])^mul(V[i][1],V[j][0]))===1;
const N=V.map((_,i)=>V.flatMap((_,j)=>E(i,j)?[j]:[])),H=[];
function dfs(P,m){let i=P.at(-1);if(P.length===15){if(E(i,0)&&P[1]<i)H.push(P);return;}
 for(const j of N[i])if(!(m>>j&1))dfs([...P,j],m|1<<j);}
dfs([0],1);
const key=P=>{let i=P.indexOf(0),R=[...P.slice(i),...P.slice(0,i)];return (R[1]<R.at(-1)?R:[0,...R.slice(1).reverse()]).join(",");};
const G=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)if((mul(a,d)^mul(b,c))===1)
 for(let f=0;f<2;f++)G.push(V.map(([x,y])=>{if(f){x=mul(x,x);y=mul(y,y);}
 return V.findIndex(([u,v])=>u===(mul(a,x)^mul(b,y))&&v===(mul(c,x)^mul(d,y)));}));
const seen=new Set(),sizes=[],parts=new Set(),patterns=new Map();
for(const P of H){
 const pi=new Map(P.map((x,j)=>[x,j])),vis=new Set(),sz=[],w=new Map();
 for(let i=0;i<15;i++){const a=(P[i]/3)|0,b=(P[(i+1)%15]/3)|0,k=[a,b].sort().join(",");
  w.set(k,1+(w.get(k)??0));}
 for(let a=0;a<15;a++)if(!vis.has(a)){let F=[a],count=0;vis.add(a);
  while(F.length){const x=F.pop(),j=pi.get(x);count++;
   for(const y of N[x])if(y!==P[(j+1)%15]&&y!==P[(j+14)%15]&&!vis.has(y)){vis.add(y);F.push(y);}}
  sz.push(count);}
 parts.add(sz.sort((a,b)=>a-b).join("+"));
 const s=[...w.values()].sort().join("");patterns.set(s,1+(patterns.get(s)??0));
 if(!seen.has(key(P))){const O=new Set(G.map(g=>key(P.map(i=>g[i]))));sizes.push(O.size);O.forEach(x=>seen.add(x));}}
if(H.length!==160||G.length!==120||[...parts].join()!=="3+12"||sizes.sort((a,b)=>a-b).join()!=="40,120")throw Error("census");
console.log({cycles:H.length,sizes,parts:[...parts],patterns:[...patterns]});
```
