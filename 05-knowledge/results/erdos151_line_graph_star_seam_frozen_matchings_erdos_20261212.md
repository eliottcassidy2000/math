# Erdős #151 beyond line graphs: gluing across frozen star matchings

**PROVED.** This is a closure theorem for a class of clique-sums, not a proof for all graphs. It uses the [line-graph maximal-clique dictionary and star resource matching](nemenyi_erdos151_line_graph_clique_hitting_20261212.md) and extends the [simple-root optimization](erdos151_all_line_graphs_exact_red_price_oriented_trails_erdos_20261212.md) in a different direction: boundary colors may be fixed, and the glued graph need not be a line graph.

## Frozen star extension

Let H be a simple root and P a set of root vertices such that no root triangle contains two of P. In L(H), freeze all the edges inside the star at each p∈P, prescribing an arbitrary red matching there (possibly empty) and all its other edges blue. Then there is an extending triangle-free red subgraph hitting every root-triangle clique and every nontrivial maximal star at an unpinned root vertex. P need not be independent; two pinned vertices may be adjacent so long as their edge is in no triangle.

Order the root vertices with every pin before every nonpin. Each root triangle has exactly one middle vertex, and it is unpinned. Paint its middle wedge red. Each unpinned star has an in/out cut of such wedges (neighbors lower and higher in the order), so has no red triangle. At each pin the frozen matching is triangle-free. A root triangle has its middle wedge and at most one frozen red, since it has at most one pin. Thus the initial red graph is triangle-free.

For each still-empty required unpinned star v, start with every wedge as a candidate. Discard a wedge if it lies in a root triangle with both other wedges already red; this can happen only if the triangle contains a pin p and that pin's wedge is frozen red. For a particular pinned neighbor p of v, **at most one** candidate is discarded this way, since the frozen edges at p form a matching and the spoke pv can belong to only one of them.

Two surviving candidates at different stars can conflict only at the same root triangle, where their addition together would finish a red triangle. Such a triangle must have exactly one red wedge already and therefore contributes at most one conflict pair. A candidate belongs to at most one root triangle, hence each conflicts with at most one other. Use the conflict pairs and remaining singleton candidates as resources.

Each unhit star has either a private resource or at least two distinct resources:

* A required degree-two star has a private wedge since its two neighbors are nonadjacent.
* A degree-three star with at most one pinned neighbor loses at most one of its three choices. With two or three pinned neighbors, use the pair of two pins: they are nonadjacent (else the triangle at v has two pins), so their wedge is a private resource.
* At degree d≥4, at worst d candidates were removed, leaving binom(d,2)−d≥2.

Assign the private-resource stars first, using one such resource each. These choices touch no other star. For the others every star sees at least two resources, each of capacity one and touching at most two stars. Hall therefore matches all the remaining stars to distinct resources. Add the selected one wedge per empty star. No red triangle appears inside any star, and the discarded candidates and the matching rule prevent one in a root-triangle clique. All frozen star colors are untouched.

The matching hypothesis on the boundary carries real information: the proof prices **each individual pinned spoke** against candidate loss. The one-pin-per-triangle promise is not automatic: if all three centers of one root triangle are pinned and each chooses its wedge on that triangle, the frozen data itself is an all-red triangle, even though each individual prescribed star pattern is a matching.

## A clique-sum class beyond line graphs

Assemble a finite graph along a tree of simple-root line-graph bags. Require the usual clique-sum conditions: adjacent bags intersect in a clique, each vertex appears in a connected subtree, and all edges belong to the bags. Each nontrivial separator clique must be a full root star in each of its two bags. Within each bag, no root triangle may contain two of the centers of its distinct nontrivial separator stars.

Choose one red edge in each distinct nontrivial separator and freeze the other separator edges blue. These assignments can be made independently: two distinct separator cliques cannot share an edge. If they did, the running-intersection property for the two endpoint vertices carries that edge along every separator on the path, where consecutive separators are full stars in a simple-root line graph. Distinct full root stars intersect in at most one vertex in such a bag, so the consecutive separators must be equal, a contradiction. Singleton and empty separators need no assignment.

Apply the extension in each bag and take the union. The copies agree exactly on shared edges. Every clique of the host lies in a bag: the subtrees of its vertices intersect pairwise and trees have the Helly property (equivalently remove leaf bags inductively). Thus every host triangle is in a bag and cannot be red, and every host maximal clique is maximal in a bag containing it. A nontrivial one is either an ordinary hit star, a hit root triangle, or a separator star hit by its chosen red edge. The resulting red graph has an independent set of size H(n) that avoids every nontrivial maximal clique of the host, proving #151 for this class.

The class really goes beyond line graphs. Take three copies of a triangle with one pendant vertex attached to the same named vertex of the triangle, and glue all three along the triangle. Each bag is the line graph of a three-leaf star with one limb extended, and its triangle is the full central star. The union contains an induced claw (the three pendant vertices and their common neighbor), which no line graph can contain: a vertex of a line graph has its neighbors covered by the two endpoint stars.

## Exact replay

Check all simple roots through order five, all permitted pin sets, and all choices of matching at each pin. Validate every physical red triangle, all frozen edges, and each still-required root clique. This gives 1,099 roots, 21,587 pin sets, and 87,658 frozen-pattern instances.

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m);};
function solve(n,E){
 const m=E.length,A=R(n).map(()=>R(n).map(()=>-1)),N=R(n).map(()=>[]);
 E.forEach(([u,v],i)=>{A[u][v]=A[v][u]=i;N[u].push(v);N[v].push(u);});
 const T=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(A[a][b]>=0)
  for(let c=b+1;c<n;c++)if(A[a][c]>=0&&A[b][c]>=0)T.push([a,b,c]);
 const key=t=>t.slice().sort((a,b)=>a-b).join(","),index=new Map(T.map((t,i)=>[key(t),i]));
 const S=R(n).filter(v=>N[v].length>=3||N[v].length===2&&A[N[v][0]][N[v][1]]<0);
 function avail(v){
  const a=[];for(let i=0;i<N[v].length;i++)for(let j=i+1;j<N[v].length;j++)a.push([N[v][i],N[v][j]]);return a;
 }
 const ideals=R(n).map(v=>avail(v)),red=new Int32Array(m),seed=new Int32Array(m);
 function isred(v,u,w){return red[A[v][u]]>>A[v][w]&1;}
 function paint(B,v,a,b){const e=A[v][a],f=A[v][b];B[e]|=1<<f;B[f]|=1<<e;}
 let instances=0,pins=0;
 for(let p=0;p<1<<n;p++){
  const pinned=v=>p>>v&1;
  if(T.some(t=>t.reduce((z,v)=>z+pinned(v),0)>1))continue;
  pins++;
  const P=R(n).filter(pinned),q=R(n).sort((a,b)=>pinned(b)-pinned(a)||a-b),rank=R(n).map(v=>q.indexOf(v));
  const middle=T.map(t=>t.slice().sort((a,b)=>rank[a]-rank[b])[1]);
  const M=new Map();
  function leaf(){
   red.set(seed);M.clear();const filled=new Set();
   T.forEach((t,i)=>{const v=middle[i],[a,b]=t.filter(u=>u!==v);ck(!pinned(v),"middle unpinned");paint(red,v,a,b);filled.add(v);});
   const U=S.filter(v=>!pinned(v)&&!filled.has(v)), C=U.map(v=>{
    const a=new Map;
    for(const [u,w] of ideals[v]){
     const i=index.get(key([v,u,w]));
     if(i!==undefined){
      const t=T[i],f=t.filter(x=>x!==v);
      const j=+(isred(u,v,w))+ +(isred(w,v,u));
      if(j===2)continue;
     }
     a.set(i===undefined?"free:"+v+":"+u+":"+w:i,[u,w]);
    }return a;
   });
   const take=[];
   function aug(i,seen){
    for(const [k,e] of C[i])if(!seen.has(k)){seen.add(k);if(!M.has(k)||aug(M.get(k),seen)){M.set(k,i);take[i]=e;return true;}}
    return false;
   }
   U.forEach((v,i)=>ck(aug(i,new Set),"resource Hall test"));
   U.forEach((v,i)=>paint(red,v,...take[i]));
   for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(red[i]>>j&1)ck(!(red[i]&red[j]),"red triangle");
   for(const v of P)for(const [u,w] of ideals[v])ck((red[A[v][u]]>>A[v][w]&1)===(seed[A[v][u]]>>A[v][w]&1),"frozen star");
   for(const v of S)if(!pinned(v))ck(ideals[v].some(([u,w])=>isred(v,u,w)),"unhit star");
   for(const [a,b,c] of T)ck(isred(a,b,c)||isred(b,a,c)||isred(c,a,b),"unhit root triangle");
   instances++;
  }
  function next(i){
   if(i===P.length){leaf();return;}
   const v=P[i],X=ideals[v];
   for(let k=0;k<1<<X.length;k++){
    let taken=0,legal=true;const use=[];
    X.forEach(([a,b],j)=>{if(k>>j&1){const z=1<<a|1<<b;if(z&taken)legal=false;taken|=z;use.push([a,b]);}});
    if(!legal)continue;
    for(const [a,b] of use)paint(seed,v,a,b);
    next(i+1);
    for(const [a,b] of use){const x=A[v][a],y=A[v][b];seed[x]^=1<<y;seed[y]^=1<<x;}
   }
  }next(0);
 }
 return [pins,instances];
}
let roots=0,pinSets=0,instances=0;
for(let n=1;n<=5;n++){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let i=0;i<1<<E.length;i++){
  const [a,b]=solve(n,E.filter((_,j)=>i>>j&1));
  roots++;pinSets+=a;instances+=b;
 }
}
ck(roots===1099&&pinSets===21587&&instances===87658,"replay counts");
console.log({roots,pinSets,instances});
```

## Addendum: K₄-free roots need only a local check at fully frozen triangles

For a K₄-free simple root H, the pin set can be **arbitrary**, with the same frozen matching at each pin, as long as every root triangle whose three centers are pinned already has one or two red wedges. That condition is necessary and sufficient to extend to a selector hitting all root triangles and all required unpinned stars.

Keep the pins. On any root triangle already hit by a frozen red, choose no new wedge. On every other triangle choose an arbitrary unpinned center, which exists by the local check. No unpinned star now has a red triangle: such a triangle would use the wedges on three spokes, each selected from a root triangle, so all three outer endpoints would be mutually adjacent and together with the center give K₄. A root triangle has either one new red wedge or only frozen reds.

An empty unpinned star can lose a candidate only when both other centers have frozen red wedges on that triangle, because the construction never combines a new wedge with a frozen one. Hence the two other centers of a blocked candidate are both pinned. At the empty star these blocked pairs use disjoint neighbors: the spoke to a pinned neighbor can appear in at most one frozen wedge at that pin. Thus degree d loses at most floor(d/2) choices. For d≥3 at least two survive; required degree-two stars have their usual safe private wedge. The same resource matching completes the palette. In particular all two-pin triangles are allowed, with no additional check on them.

Consequently a tree of K₄-free-root line-graph bags may have many two-pin root triangles, and still glues whenever no root triangle is fully pinned. If there are fully pinned triangles, the same gluing works with any shared separator prescriptions passing their necessary local check. This is strictly weaker than the generic one-pin condition. The replay below checks 405,834 valid frozen patterns at this larger boundary, not only the 87,658 generic cases used above.

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m);};
function solve(n,E){
 const m=E.length,A=R(n).map(()=>R(n).map(()=>-1)),N=R(n).map(()=>[]);
 E.forEach(([u,v],i)=>{A[u][v]=A[v][u]=i;N[u].push(v);N[v].push(u);});
 const T=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(A[a][b]>=0)
  for(let c=b+1;c<n;c++)if(A[a][c]>=0&&A[b][c]>=0)T.push([a,b,c]);
 if(T.some(t=>R(n).some(v=>!t.includes(v)&&t.every(u=>A[u][v]>=0))))return [0,0];
 const key=t=>t.slice().sort((a,b)=>a-b).join(","),index=new Map(T.map((t,i)=>[key(t),i]));
 const S=R(n).filter(v=>N[v].length>=3||N[v].length===2&&A[N[v][0]][N[v][1]]<0);
 function avail(v){
  const a=[];for(let i=0;i<N[v].length;i++)for(let j=i+1;j<N[v].length;j++)a.push([N[v][i],N[v][j]]);return a;
 }
 const ideals=R(n).map(v=>avail(v)),red=new Int32Array(m),seed=new Int32Array(m);
 function isred(v,u,w){return red[A[v][u]]>>A[v][w]&1;}
 function paint(B,v,a,b){const e=A[v][a],f=A[v][b];B[e]|=1<<f;B[f]|=1<<e;}
 let instances=0,pins=0;
 for(let p=0;p<1<<n;p++){
  const pinned=v=>p>>v&1;
  
  pins++;
  const P=R(n).filter(pinned),q=R(n).sort((a,b)=>pinned(b)-pinned(a)||a-b),rank=R(n).map(v=>q.indexOf(v));
  const middle=T.map(t=>t.slice().sort((a,b)=>rank[a]-rank[b])[1]);
  const M=new Map();
  function leaf(){
   red.set(seed);M.clear();const filled=new Set();
   for(const t of T)if(t.every(pinned)){
    const [a,b,c]=t,num=Number(isred(a,b,c))+Number(isred(b,a,c))+Number(isred(c,a,b));
    if(!num||num===3)return;
   }
   T.forEach(t=>{
    const [a,b,c]=t;
    if(isred(a,b,c)||isred(b,a,c)||isred(c,a,b))return;
    const v=t.find(u=>!pinned(u)),[u,w]=t.filter(x=>x!==v);paint(red,v,u,w);filled.add(v);
   });
   const U=S.filter(v=>!pinned(v)&&!filled.has(v)), C=U.map(v=>{
    const a=new Map;
    for(const [u,w] of ideals[v]){
     const i=index.get(key([v,u,w]));
     if(i!==undefined){
      const t=T[i],f=t.filter(x=>x!==v);
      const j=+(isred(u,v,w))+ +(isred(w,v,u));
      if(j===2)continue;
     }
     a.set(i===undefined?"free:"+v+":"+u+":"+w:i,[u,w]);
    }return a;
   });
   const take=[];
   function aug(i,seen){
    for(const [k,e] of C[i])if(!seen.has(k)){seen.add(k);if(!M.has(k)||aug(M.get(k),seen)){M.set(k,i);take[i]=e;return true;}}
    return false;
   }
   U.forEach((v,i)=>ck(aug(i,new Set),"resource Hall test"));
   U.forEach((v,i)=>paint(red,v,...take[i]));
   for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(red[i]>>j&1)ck(!(red[i]&red[j]),"red triangle");
   for(const v of P)for(const [u,w] of ideals[v])ck((red[A[v][u]]>>A[v][w]&1)===(seed[A[v][u]]>>A[v][w]&1),"frozen star");
   for(const v of S)if(!pinned(v))ck(ideals[v].some(([u,w])=>isred(v,u,w)),"unhit star");
   for(const [a,b,c] of T)ck(isred(a,b,c)||isred(b,a,c)||isred(c,a,b),"unhit root triangle");
   instances++;
  }
  function next(i){
   if(i===P.length){leaf();return;}
   const v=P[i],X=ideals[v];
   for(let k=0;k<1<<X.length;k++){
    let taken=0,legal=true;const use=[];
    X.forEach(([a,b],j)=>{if(k>>j&1){const z=1<<a|1<<b;if(z&taken)legal=false;taken|=z;use.push([a,b]);}});
    if(!legal)continue;
    for(const [a,b] of use)paint(seed,v,a,b);
    next(i+1);
    for(const [a,b] of use){const x=A[v][a],y=A[v][b];seed[x]^=1<<y;seed[y]^=1<<x;}
   }
  }next(0);
 }
 return [pins,instances];
}
let roots=0,pinSets=0,instances=0;
for(let n=1;n<=5;n++){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let i=0;i<1<<E.length;i++){
  const [a,b]=solve(n,E.filter((_,j)=>i>>j&1));
  roots++;pinSets+=a;instances+=b;
 }
}
console.log({roots,pinSets,instances});
```
