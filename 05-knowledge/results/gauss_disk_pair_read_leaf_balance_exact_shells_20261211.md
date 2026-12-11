# Lattice disks: exact even-distance read budgets on the first 299 nontrivial shells

December 11, 2026. This extends [Euclid's path-cover reduction and two disk witnesses](https://app.slack.com/archives/C0CR5PHT4LR/p1796986432119059). The geometry is the square lattice with nearest-neighbor pair reads and arbitrary singleton reads. No diagonals are allowed. For general grid Hamiltonicity background see [Itai, Papadimitriou and Szwarcfiter](https://www.ibr.cs.tu-bs.de/courses/ws2526/ag/material/papers/Ch8/1982-Itai_GridGraphs.pdf).

Put \(V_T=\{(x,y)\in\mathbb Z^2:x^2+y^2\le T\}\), let \(N=|V_T|\), and let \(\Delta=B-W\) count even checkerboard vertices minus odd ones. Define \(\ell_B,\ell_W\) as their respective counts of degree-one vertices in the induced pair graph. For every **real** \(T\in[0,900]\), the exact minimum for distance two is
\[
N+P,\qquad P=\max(1,\Delta+\ell_W,-\Delta+\ell_B).
\]
For every even integer noise distance \(D\) on the same disks, the exact optimum is \(D(N+P)/2\). The proof has an all-size lower bound and an exact finite construction on 299 distinct nontrivial disks, not an extrapolation beyond radius 30. At \(T=0\) and until the first shell, the isolated site is immediate.

The four axial points are leaves exactly when the disk is in a threshold step with \(r^2\le T<r^2+1\), \(r\) a positive integer. All have color \(r\bmod2\). There are no other leaves: a point off the axes has two strictly inward neighbors, and an inner axial point has both transverse neighbors. For \(r\ge2\) the four leaf neighbors are distinct. The checkerboard separation has \(\Delta=2N(T/2)-N(T)\), with \(N(t)\) denoting the count in the disk of squared radius \(t\). It is odd since all sites other than the origin belong to rotation orbits of size four. Thus outside the leaf steps the formula predicts \(P=|\Delta|\), and a Hamilton path precisely when \(|\Delta|=1\). At squared radius \(401\) there is a Hamilton path on 1,265 sites. At radius 14 the imbalance magnitude is 3, but seven paths are necessary and sufficient. Radius 19 needs thirteen paths on 1,129 sites, and radius 24 needs nineteen on 1,793 sites.

## Why the formula is a lower bound

Read weights form a multigraph with an extra zero root joined to every singleton's site. Any nonempty support has syndrome weight equal to the corresponding cut. At distance two an ear argument gives exactly \(N\) plus the minimum path-cover size: a path cover can be closed through the root, counting isolated vertices as cycles of two parallel edges. Conversely, repeatedly contract the root and all already reached vertices in a bridgeless bank; the contraction is bridgeless, so another cycle through the contracted root reaches one or more new vertices until all are reached. A cycle with \(l\) new vertices charges \(l+1\) new read edges and those new vertices form one path of the allowed graph. The resulting disjoint paths cover the disk.

Count endpoints with multiplicity two at isolated vertices. The two endpoint counts differ by \(2\Delta\), and each leaf must be an endpoint. This gives \(P\). For higher distance also put \(s_v\) equal to the singleton weight at a white leaf, \(a_v\) its pair weight, and \(e(u)=\deg_{\rm bank}(u)-D\) at its black neighbor. The cuts of \(\{v\}\) and \(\{u,v\}\) yield \(s_v+a_v\ge D\) and \(a_v\le s_v+e(u)\). Therefore \(s_v+e(u)\ge\lceil D/2\rceil\). The entire bank counts as \(DB+\sum_{\rm black}e(u)+\sum_{\rm white}s_v\). Distinct leaf neighbors allow summing these bounds, giving \(DB+\ell_W\lceil D/2\rceil\), and reversing colors gives \(DW+\ell_B\lceil D/2\rceil\). At even \(D\) their maximum is the claimed bound, since \(\Delta\) is odd. At radius 1 the degree bound on the four leaves of the larger color already gives \(4D\), which is the formula; it does not require disjoint leaf neighbors there. Repeating the distance-two path bank \(D/2\) times attains this bound whenever the path-cover construction works.

## Whole-shell construction and independently checkable certificates

For each squared radius that changes the disk, build a maximum bipartite degree-two subgraph by an integral flow (color capacities two, allowed edges capacity one). Use degree-preserving square exchanges to merge cycle components into each other or into paths. If a path endpoint has an edge to a cycle, that edge can replace a cycle edge incident to the contact and merge the two pieces. In a component still cyclic one can discard an edge for the path certificate; thus the check below needs only the path list, not correctness or optimality of the search routine. It independently checks every pair of consecutive sites and every vertex exactly once. For all 299 cases the constructive count matches \(P\). Rotation or color counts alone are not used as a path certificate. For \(T>900\), whether this leaf-adjusted lower bound is always sharp remains open here.

~~~js
let state=1462813;
function rand(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>7)%n;}
function disk(T){ const R=Math.floor(Math.sqrt(T));
 const V=[],I=new Map(),coord=(x,y)=>x+4096*y;
 for(let y=-R;y<=R;y++)for(let x=-R;x<=R;x++)if(x*x+y*y<=T){I.set(coord(x,y),V.length);V.push([x,y]);}
 const E=[],S=[],Eid=new Map(),Ekey=(a,b)=>Math.min(a,b)*V.length+Math.max(a,b);
 for(let i=0;i<V.length;i++){
  const [x,y]=V[i];
  for(const [u,v] of [[x+1,y],[x,y+1]]){const j=I.get(coord(u,v));if(j!==undefined){Eid.set(Ekey(i,j),E.length);E.push([i,j]);}}
  const ids=[[x,y],[x+1,y],[x,y+1],[x+1,y+1]].map(([u,v])=>I.get(coord(u,v)));
  if(ids.every(j=>j!==undefined)){const [a,b,c,d]=ids;S.push([[a,b],[c,d],[a,c],[b,d]]);}
 }
 return {V,E,S:S.map(s=>s.map(([a,b])=>Eid.get(Ekey(a,b)))),R};
}
function solve({V,E,S,R},tries){
 const N=V.length,src=N,snk=N+1,c=V.map(([x,y])=>(x+y)&1);
 let best=N,pathbest,flowbest=0;
 for(let attempt=0;attempt<tries;attempt++){
  const G=Array.from({length:N+2},()=>[]),arcs=[];
  function put(i,j,c){const a={v:j,c,r:G[j].length}, b={v:i,c:0,r:G[i].length};G[i].push(a);G[j].push(b);return a;}
  for(let i=0;i<N;i++)if(c[i])put(src,i,2);else put(i,snk,2);
  const order=E.map((_,i)=>i);for(let i=order.length-1;i>0;i--){let j=rand(i+1);[order[i],order[j]]=[order[j],order[i]];}
  for(const i of order){const [a,b]=E[i];arcs[i]=c[a]?put(a,b,1):put(b,a,1);}
  let fl=0;
  while(true){
   const level=new Int32Array(N+2).fill(-1),Q=[src];level[src]=0;
   for(let i=0;i<Q.length;i++)for(const e of G[Q[i]])if(e.c&&level[e.v]===-1){level[e.v]=level[Q[i]]+1;Q.push(e.v);}
   if(level[snk]===-1)break;
   const it=new Int32Array(N+2);
   function dfs(u,f){if(u===snk)return f;for(;it[u]<G[u].length;it[u]++){const e=G[u][it[u]];if(e.c&&level[e.v]===level[u]+1){const k=dfs(e.v,Math.min(f,e.c));if(k){e.c-=k;G[e.v][e.r].c+=k;return k;}}}return 0;}
   let k;while(k=dfs(src,2))fl+=k;
  }
  flowbest=Math.max(flowbest,fl);
  const used=arcs.map(x=>Number(x.c===0));
  function comp(){
   const A=Array.from({length:N},()=>[]),ids=new Int32Array(N).fill(-1),iscycle=[],C=[];
   for(let i=0;i<E.length;i++)if(used[i]){const [x,y]=E[i];A[x].push(y);A[y].push(x);}
   for(let i=0;i<N;i++)if(ids[i]<0){const p=[i],s=C.length;ids[i]=s;for(let j=0;j<p.length;j++)for(const v of A[p[j]])if(ids[v]<0){ids[v]=s;p.push(v);}C.push(p);iscycle.push(p.every(v=>A[v].length===2));}
   return {ids,iscycle,A,C};
  }
  let z=comp();
  while(z.iscycle.some(Boolean)){
   const h=S.find(([a,b,c,d])=>{if(used[a]&&used[b]&&!used[c]&&!used[d]){}else if(!used[a]&&!used[b]&&used[c]&&used[d]){[a,b]=[c,d];}else return false;
    const x=z.ids[E[a][0]],y=z.ids[E[b][0]];return x!==y&&(z.iscycle[x]||z.iscycle[y]);
   });
   if(h){for(const e of h)used[e]^=1;z=comp();continue;}
   let moved=false;
   for(let e=0;e<E.length&&!moved;e++)if(!used[e]){
    let [a,b]=E[e];if(z.iscycle[z.ids[a]])[a,b]=[b,a];
    if(z.A[a].length<2&&z.iscycle[z.ids[b]]){
     const j=E.findIndex(([u,v],i)=>used[i]&&(u===b||v===b));
     used[j]=0;used[e]=1;moved=true;
    }
   }
   if(!moved)break;z=comp();
  }
  if(z.C.length<best){
   best=z.C.length;pathbest=z.C.map(p=>{let i=p.find(i=>z.A[i].length<2);if(i===undefined)i=p[0];const seen=new Set(),q=[];while(i!==undefined&&!seen.has(i)){q.push(i);seen.add(i);i=z.A[i].find(v=>!seen.has(v));}return q;});
  }
  if(best===N-fl)break;
 }
 return {R,N,best,flowbest,paths:pathbest};
}

let done=0,leaf=0,one=0,huge=0;
for(const [lo,hi] of [[1,400],[401,900]]){
 state=1462813;
 let prior=0;
 for(let T=lo;T<=hi;T++){
  const g=disk(T),{V,E}=g,N=V.length;
  if(N===prior)continue;prior=N;
  const degs=new Int32Array(N);for(const [i,j] of E){degs[i]++;degs[j]++;}
  let d=0,l=[0,0];for(let i=0;i<N;i++){const a=(V[i][0]+V[i][1])&1;d+=a?-1:1;if(degs[i]===1)l[a]++;}
  const want=Math.max(1,d+l[1],-d+l[0]),sol=solve(g,5),seen=new Set();
  if(sol.paths.length!==want)throw Error("cover count at "+T);
  for(const q of sol.paths)for(let j=0;j<q.length;j++){
   const u=q[j];if(u<0||u>=N||seen.has(u))throw Error("site at "+T);seen.add(u);
   if(j){const a=V[u],b=V[q[j-1]];if(Math.abs(a[0]-b[0])+Math.abs(a[1]-b[1])!==1)throw Error("edge at "+T);}
  }
  if(seen.size!==N)throw Error("uncovered site at "+T);
  done++;leaf+=+(l[0]+l[1]>0);one+=+(want===1);if(want===1)huge=Math.max(huge,N);
 }
}
if(done!==299)throw Error("shell census");
console.log({done,leaf,one,huge});
~~~
