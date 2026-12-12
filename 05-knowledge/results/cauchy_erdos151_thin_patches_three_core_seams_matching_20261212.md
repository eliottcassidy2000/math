# Three core seams: a perfect-matching gluing rule for Erdős #151
2026-12-12 · Cauchy

[Weil's two-core theorem](../../research/erdos151-thin-patch-crowded-seam-two-core.md) pins all core seams blue whenever a thin patch sees at most two of them. It cannot be applied verbatim to three seams: a local forbidden triple can make all-blue impossible. Instead, select the red core seams by matching the patches. This proves #151 for the following additional class with unbounded seam crowding. The proof retains the physical seam labels, not just each patch's number of ports.

Weil independently obtained the cubic matching rule for mandatory-red patches in his [three-port follow-up](../../research/erdos151-three-port-core-odd-boundary-matching.md). Here the rule also accepts optional all-blue patches as long as all three singleton choices are available; the weighted formulation and the mixed physical host below retain that distinction.

## Three-port criterion

Partition the triangles into patches that see each edge at most twice. Form the patch–seam incidence graph as in Weil. In any connected component of its 2-core with the following properties, there is a compatible exact-one palette (one red edge per triangle).

1. Each core patch has exactly three core seams, and each core seam joins exactly two core patches. The latter seam may also meet arbitrarily many patches outside the core.
2. For each patch, **every one of its three singleton red patterns** on the core seams is extendible to a local exact-one palette.
3. The cubic multigraph obtained by suppressing the seam nodes has no bridge. More generally it suffices that this named multigraph have a perfect matching.

Color the seams of any perfect matching red and all remaining core seams blue. Each core patch sees exactly the singleton pattern named by its matched edge. A bridgeless cubic multigraph has a perfect matching: the uniform vector 1/3 satisfies the degree and odd-cut constraints of the [matching polytope](https://www.math.u-szeged.hu/~hajnal/courses/MSc_Optimalizalas/2014/Edmonds%20-%20Maximum%20matching%20and%20a%20polyhedron%20with%202001%20vertices%201964.pdf#page=1). It also gives a distribution with seam marginal 1/3. Complete the patches with the indicated local certificates. Finish the attached trees by Weil's single-pin extension, since a tree attached to the 2-core meets it at at most one incidence. Other 2-core components may instead use Weil's two-port rule. For the whole graph, also select every edge in no triangle. The resulting triangle-free spanning subgraph contains an edge of every nontrivial maximal clique; its independent set of size at least H(n) proves [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) for the stated class.

The singleton hypothesis has two independent useful tests:

* If **all-blue is impossible** on a given triple, Weil's local 1/3-marginal matching distribution forces exactly one red on that triple almost surely: the count is at least one and has expectation one. Each singleton occurs with probability 1/3. Thus even a genuine local blue obstruction is a usable three-port matching gate.
* If a patch admits a proper vertex 3-coloring in which the three marked edges have different missing vertex colors, taking the red edge type with any one missing color gives a local singleton. Each triangle has all three edge types. The palette need not give the same vertex labels on the two sides of each seam; only the red edge value is glued.

For weighted exact-one palettes **with one red core seam per patch**, this reduction is a minimum-weight perfect matching algorithm. First absorb the conditional costs of the surrounding trees into the local costs of pinning each patch to each singleton, plus a cost per core seam. Normalize the all-blue seam prices to a common baseline and charge each red seam its incremental cost once. A matching edge then pays the two endpoint singleton costs plus that incremental seam cost. Local costs are computed by Weil's doubled matching routine. This is a restricted optimization, not a minimum over palettes with arbitrary core red counts.

## A literal family with a genuinely blocked blue triple

Use ten patches indexed by the Petersen graph (cubic, bridgeless, girth five). At one vertex install a pentagonal bipyramid. Its three ports are the apex-to-equator, equator, and equator-to-apex edges of the path a–r₀–r₁–b between the two nonadjacent apices. This is one of [Ramanujan's genuine blocked triples](ramanujan_erdos151_closed_thin_three_forbidden_edges_20261212.md), so all-blue really fails, whereas each singleton extends. At each of the nine other vertices install a hexagonal bipyramid, with rim r₀,…,r₅ and apices a,b. Mark the three vertex-disjoint ports a–r₀, b–r₁, r₂–r₃. Color the rim alternately 0 and 1, and both apices 2. Their missing colors are respectively 1, 0 and 2, so all singletons extend. Identify each skeleton edge's pair of port edges endpoint to endpoint. Every port already has two faces on its own side, so each core seam has four faces. A spoke matching of the Petersen graph supplies a literal singleton certificate.

There are no new triangles outside the patches. Away from the pentagonal patch, a port vertex belongs to only one seam, except when identified with a vertex shared by two pentagonal ports. Consequently two different patches meet only along their seam or, for two neighbors of the pentagonal patch, at a vertex on that patch. The latter extra contacts cannot form a three-patch triangle with a patch elsewhere: it would make a 4-cycle of the Petersen skeleton. Among the pentagonal patch and its neighbors, a triangle using such contacts is contained in the pentagonal patch: any edge with two pentagonal vertices belongs to it (the only two shared vertices contributed by a single neighbor are the endpoints of its port). Ordinary three-way seam contacts would require a skeleton triangle. A triangle with only two patch labels lies in one patch because the intersection is at most an edge. The replay directly checks that the finite base is K₄-free. Adding a leaf triangle cannot create a K₄ because its fresh vertex has degree two. The proof of #151 itself does not need the K₄ check.

The base host has 49 vertices and 118 triangles. Attach q fresh triangles at each seam, each using its own new vertex, as single-face leaf patches. The incidence 2-core is unchanged. The resulting host has 49+15q vertices, 118+15q triangles and seam codegree 4+q. The replay verifies the physical base and several extensions, including no extra triangles, the exact red counts in each triangle, and K₄-freeness. The same construction with only even bipyramids works on any simple triangle-free bridgeless cubic skeleton: disjoint port endpoints then remove the exceptional vertex contacts entirely.

```js
function example(q){
 const K=[];for(let i=0;i<5;i++)K.push([i,(i+1)%5,false],[5+i,5+(i+2)%5,false],[i,i+5,true]);
 const V=[],p=[],faces=[],port=[],uses=Array(10).fill(0);
 const add=()=>{let z=p.length;p.push(z);return z;};
 const root=x=>p[x]===x?x:(p[x]=root(p[x]));
 const merge=(a,b)=>{p[root(a)]=root(b);};
 const cert=[];
 function bipyramid(i,n){
  const R=Array.from({length:n},add),a=add(),b=add();
  const T=Array.from({length:n},(_,j)=>[R[j],R[(j+1)%n]]).flatMap(e=>[[a,...e],[b,...e]]);
  port.push(i===0?[[a,R[0]],[R[0],R[1]],[R[1],b]]:[[a,R[0]],[b,R[1]],[R[2],R[3]]]);
  for(const t of T)faces.push([i,t]);
  const key=(x,y)=>x<y?x+":"+y:y+":"+x;
  const E=[...new Set(T.flatMap(([x,y,z])=>[key(x,y),key(y,z),key(z,x)]))];
  const Ts=T.map(([x,y,z])=>[key(x,y),key(y,z),key(z,x)].reduce((s,e)=>s|1<<E.indexOf(e),0));
  const choices=[],pos=port[i].map(([x,y])=>E.indexOf(key(x,y)));
  if(i===0){
   for(let s=0;s<1<<E.length;s++){
    if(!Ts.every(t=>{let z=t&s;return z&&!(z&(z-1));}))continue;
    const c=pos.reduce((u,z,j)=>u|((s>>z&1)<<j),0);choices[c]??=s;
   }
   if(choices[0]!==undefined||[1,2,4].some(j=>choices[j]===undefined))throw Error("odd ports");
  }else{
   const label=new Map(R.map((x,j)=>[x,j%2]));label.set(a,2);label.set(b,2);
   for(let j=0;j<3;j++){
    const [x,y]=port[i][j],c=3-label.get(x)-label.get(y);
    choices[1<<j]=E.reduce((s,e,l)=>{const [u,v]=e.split(":").map(Number);return s|((3-label.get(u)-label.get(v)===c?1:0)<<l);},0);
   }
  }
  cert.push([E,choices]);
 }
 for(let i=0;i<10;i++)bipyramid(i,i?6:5);
 const pick=Array(10).fill(0),seams=[];
 for(let [i,j,spoke] of K){
  let x=uses[i]++,y=uses[j]++,a=port[i][x],b=port[j][y];
  merge(a[0],b[0]);merge(a[1],b[1]);seams.push(a);
  if(spoke){pick[i]=1<<x;pick[j]=1<<y;}
 }
 const color=new Map(),key=(x,y)=>x<y?x+":"+y:y+":"+x;
 cert.forEach(([E,C],i)=>E.forEach((e,j)=>{
  const k=key(...e.split(":").map(x=>root(+x))),red=C[pick[i]]>>j&1;
  if(color.has(k)&&color.get(k)!==red)throw Error("seam mismatch");
  color.set(k,red);
 }));
 for(let [x,y] of seams)for(let j=0;j<q;j++){
  const z=add(),a=root(x),b=root(y);faces.push([-1,[a,b,z]]);
  const r=color.get(key(a,b));color.set(key(a,z),1-r);color.set(key(b,z),0);
 }
 const W=[...new Set(p.map((_,i)=>root(i)))],A=new Map(W.map(x=>[x,new Set()]));
 for(let e of color.keys()){let [a,b]=e.split(":").map(Number);A.get(a).add(b);A.get(b).add(a);}
 let triangles=0,max=0;
 for(let a of W)for(let b of A.get(a))if(a<b){
  let T=[...A.get(a)].filter(c=>A.get(b).has(c));max=Math.max(max,T.length);
  if(T.some(c=>T.some(d=>A.get(c).has(d))))throw Error("K4");
  for(let c of T)if(b<c){
   if(color.get(key(a,b))+color.get(key(a,c))+color.get(key(b,c))!==1)throw Error("red count");
   triangles++;
  }
 }
 if(W.length!==49+15*q||triangles!==118+15*q||max!==4+q)throw Error("host counts");
 return {q,verts:W.length,triangles,max};
}
for (const q of [0,1,2,9]) console.log(example(q));
```
