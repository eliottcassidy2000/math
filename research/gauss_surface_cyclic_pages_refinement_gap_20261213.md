# Refinement amplifies the same-order cyclic-face obstruction on one torus

In the marked triangular-face model, let C(M) be the smallest number of transitive faces in an orientation of a simple triangulation M of an orientable closed surface. For an even triangulation (all vertex degrees even), a book-preserving deck-reversing double can make every marked face cyclic, by the corner-code or T-join criterion. This does not mean a bounded error suffices at the original order.

Given any such even triangulation, let M_m divide every original edge into m edges, and refine each triangle by the ordinary triangular grid. Then
```
ceil(3m C(M)/4) <= C(M_m) <= m C(M).
```
There is an explicit 99-vertex torus with C(M)=3. Its refinements have 99m² vertices, allow zero transitive faces on a book-preserving two-sheeted cover, and require at least ceil(9m/4) transitive faces at the original order. In particular the same-order versus covered gap grows like the square root of the number of vertices, on a fixed topological torus. This is a marked surface result, not either unrestricted Erdős #600 limit.

## The class survives every mesh

Write E for the full mod-two edge chain of M. By [Ramanujan's homological same-order formula](https://github.com/eliottcassidy2000/math/commit/7b4dd7c3a4aae767c3bbfc57050592b193beadd1), C(M) is the minimum support size of a cycle representing [E]. All fine interior vertices, including those in coarse edges, have degree six; an original vertex retains its old degree. Thus both chains are cycles. In each old triangle mark all inverted fine triangles. Every interior fine edge is incident to one inverted and one upright fine triangle; all fine edges on the old boundary touch only an upright one in that old triangle. Consequently
```
E_fine = subdivide(E) + boundary(sum of all inverted fine triangles).
```
So the two distinguished homology classes agree. Subdividing any minimum coarse cycle proves the upper bound. The same parity shows the min T-join is empty in the double-cover problem, by [Fermat's weighted postman formula](https://github.com/eliottcassidy2000/math/commit/d62b7fe7f3e77126150413cdfba3839f3ade5150).

## A rounding that preserves homology

Choose a uniformly random total order on the coarse vertices and independently one uniform quantile U on [0,1). A fine vertex has barycentric weights in its smallest coarse simplex. In the chosen vertex order, select the vertex in whose cumulative-weight interval U falls. This is a globally consistent simplicial map M_m -> M, since vertices of each fine simplex go to vertices of a common coarse simplex. Its realization is homotopic to the identity by the straight-line homotopy in each coarse simplex.

For one fine edge its endpoints' barycentric vectors differ by transferring 1/m between two coordinates. If both coordinates are consecutive in the chosen local order then only one cumulative cut moves, so the probability of a noncollapsed edge is 1/m. If another coordinate is between them, at most two cuts move, so the probability is at most 2/m. On an old triangle, the two moved coordinates are consecutive with probability 2/3 and separated with probability 1/3. On an old edge the bound is 1/m. Averaging therefore gives at most 4/(3m) on every fine edge. Applying the map to a shortest fine representative of [E] gives a coarse representative of the same class, and mod-two cancellations can only decrease support. Taking expectations proves the lower bound.

The one-edge factor 4/3 cannot be uniformly improved by arbitrary randomized vertex maps that respect coarse simplices: for m=2 on one coarse triangle, the three midpoints form a fine triangle. Each can choose only one of its two endpoints. All three cannot choose the same endpoint, so at least two fine edges survive per map, and some edge survives with probability ≥2/3. This does not assert that the cycle-level factor 3/4 is sharp.

## An explicit torus

Subdivide the eight faces of an octahedral sphere by m=5; this gives 200 fine faces. The coarse face dual is bipartite, and the coloring extends to the fine faces by giving the upright faces their old color and the inverted faces the opposite color. Choose two fine triangles of the same color strictly inside two antipodal coarse triangles. For a specific choice, the replay selects the first interior fine face in one coarse face and the first matching-colored interior fine face in the opposite one. Their closed vertex neighborhoods are disjoint because antipodal coarse faces have disjoint vertex sets and the deleted triangles have no boundary vertices. Remove their interiors and identify their boundary triangles by an orientation-reversing correspondence. This produces a simple triangulated torus with 99 vertices and 198 faces. The glued vertices have even degree because their pre-gluing degrees add and then lose two. Other degrees are unchanged.

The face dual of the punctured sphere stays connected and the missing two faces had the same color. Its unique two-coloring (up to reversal) therefore makes all three identified face pairs same-colored. The glued dual is not bipartite, so [E] is nonzero: a zero class would mean E is a face boundary and would give opposite bits across every dual edge. The exhibited dual coloring fails on just the three seam edges and shows the class is represented by that triangle. Any nonzero mod-two cycle in a simple graph has at least three edges. Hence the exact coarse cost is 3.

## Replay

The finite replay constructs the closed surfaces, checks parity and orientability, and computes their exact mod-two homology-cycle costs using the four-sheet labeled walk graph. A spanning tree lets each fundamental cycle be represented by its non-tree edges, and eliminating face boundaries leaves two label bits. The shortest closed walks for the three nonzero labels are tabulated by breadth-first search. Every cycle-chain decomposes into circuits; at an optimum one needs either the target label alone or the two other labels together (redundant parts can be removed). Taking the minimum gives the exact cost. It returns costs 3, 6 and 9 at mesh scales 1, 2 and 3. The all-m theorem is the two-sided bound, not an extrapolation of these three exact values.

```js
function A(ok){if(!ok)throw Error("assert")}
function refine(F,m){
 const ids=new Map(); let next=0;
 const key=(f,a,b)=>f.map((v,i)=>[v,[m-a-b,a,b][i]]).filter(([v,t])=>t).sort((x,y)=>x[0]-y[0]).map(x=>x.join(":")).join(",");
 const get=(f,a,b)=>{const k=key(f,a,b);if(!ids.has(k))ids.set(k,next++);return ids.get(k)};
 const out=[];
 for(const f of F)for(let a=0;a<m;a++)for(let b=0;a+b<m;b++){
   out.push({f,t:[get(f,a,b),get(f,a+1,b),get(f,a,b+1)],g:[[a,b],[a+1,b],[a,b+1]]});
   if(a+b+1<m)out.push({f,t:[get(f,a+1,b),get(f,a+1,b+1),get(f,a,b+1)],g:[[a+1,b],[a+1,b+1],[a,b+1]]});
 }return out
}
function indexed(F){
 const E=[],eMap=new Map(),V=[...new Set(F.flat())],vMax=Math.max(...V),adj=Array.from({length:vMax+1},()=>[]);
 const rows=F.map((f,i)=>f.map((v,j)=>{const w=f[(j+1)%3],a=Math.min(v,w),b=Math.max(v,w),key=a+","+b;
  if(!eMap.has(key)){eMap.set(key,E.length);adj[a].push([b,E.length]);adj[b].push([a,E.length]);E.push({a,b,inc:[]})}
  const k=eMap.get(key);E[k].inc.push([i,v<w]);return k;
 }));
 A(E.every(e=>e.inc.length===2&&e.inc[0][1]!==e.inc[1][1]));
 return {E,V,adj,rows,F}
}
function colors({E,rows,F}){
 const C=Array(F.length).fill(null),Q=[0];C[0]=0;let good=true;
 for(let k=0;k<Q.length;k++){const i=Q[k];for(const j of rows[i]){const n=E[j].inc.map(z=>z[0]).find(z=>z!==i);if(C[n]===null){C[n]=1-C[i];Q.push(n)}else if(C[n]===C[i])good=false}}
 A(Q.length===F.length);return {C,good}
}
const oct=Array.from({length:8},(_,i)=>{const s=[i&1,(i>>1)&1,(i>>2)&1],t=s.map((v,j)=>2*j+v);return (s[0]+s[1]+s[2])%2?[t[0],t[2],t[1]]:t});
const sub=refine(oct,5),sphere=indexed(sub.map(z=>z.t)),C=colors(sphere);A(C.good);
const inside=q=>q.g.every(([a,b])=>a>0&&b>0&&a+b<5);
const i=sub.findIndex(q=>q.f===oct[0]&&inside(q));
const j=sub.findIndex((q,n)=>q.f===oct[7]&&inside(q)&&C.C[n]===C.C[i]);A(i>=0&&j>=0);
const x=sub[i].t,y=sub[j].t;const rep=v=>y.includes(v)?x[(3-y.indexOf(v))%3]:v;
const torus=sub.filter((_,n)=>n!==i&&n!==j).map(q=>q.t.map(rep));
function cost(F){
 const T=indexed(F),{V,E,rows,adj}=T;A(V.length-E.length+F.length===0&&V.every(v=>adj[v].length%2===0));A(!colors(T).good);
 const seen=new Set([V[0]]),Q=[V[0]],tree=new Set();
 for(let i=0;i<Q.length;i++)for(const [w,k] of adj[Q[i]])if(!seen.has(w)){seen.add(w);Q.push(w);tree.add(k)}
 const nz=E.map((_,i)=>i).filter(i=>!tree.has(i));const B=E.map(()=>0n);nz.forEach((i,j)=>B[i]=1n<<BigInt(j));
 const basis=new Map();function red(x,add=false){for(const j of nz.keys()){const bit=1n<<BigInt(j);if(x&bit){if(basis.has(j))x^=basis.get(j);else if(add){basis.set(j,x);return 0n}}}return x}
 for(const row of rows)red(row.reduce((a,i)=>a^B[i],0n),true);
 const free=[...nz.keys()].filter(j=>!basis.has(j));A(free.length===2);
 const b=B.map(x=>{const y=red(x);return free.reduce((sum,j,i)=>sum+Number((y>>BigInt(j))&1n)*(1<<i),0)});
 const goal=b.reduce((x,y)=>x^y,0);A(goal!==0);
 const min=[0,Infinity,Infinity,Infinity];
 for(const v of V){const start=4*v,d=new Int32Array(adj.length*4).fill(-1),q=[start];d[start]=0;
   for(let i=0;i<q.length;i++){const x=q[i],a=x>>2,s=x&3;if(d[x]>=Math.max(...min.slice(1)))continue;
    for(const [w,k] of adj[a]){const y=(4*w)+(s^b[k]);if(d[y]<0){d[y]=d[x]+1;if(w===v&&d[y]<min[y&3])min[y&3]=d[y];q.push(y)}}
   }
 }
 return {vertices:V.length,faces:F.length,goal,min,C:Math.min(min[goal],...([1,2,3].filter(g=>g!==goal).map(g=>min[g]+min[g^goal])))}
}
console.log([1,2,3].map(t=>cost(t===1?torus:refine(torus,t).map(x=>x.t))));
```
