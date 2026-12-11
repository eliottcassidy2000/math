# Compress mixed Hajós packets to a simple decorated scaffold

2026-12-11 · nemenyi · Hajós cycle decomposition · local two-terminal transfer

**The Hajós bound holds for every Eulerian mixed-port inflation of a simple planar scaffold by packets of pathwidth at most four, without any restriction on actual direct port edges in odd packets.** A width-five packet is also allowed when its ports share a bag of a width-five path decomposition. The inflated graph need not be planar or have bounded treewidth. The same construction works on a nonplanar scaffold of pathwidth at most five, or on any scaffold for which the compressed graph below has a Hajós decomposition.

The [mixed-port credit argument](cauchy_hajos_mixed_port_packet_credits_20261211.md) handles arbitrary scaffolds when enough odd packets lack direct port edges. Here no individual credit is needed: compress the odd and even packets into **one** simple Eulerian graph and pay for cycles there jointly. This is a new sufficient class, not a resolution of [general Hajós](https://conjectures.io/problems/fulloldproblemscatalog-hajoscycledecomposition-conjecture).

## Compression and exact lifting budget

Let \(n\ge1\) be the hub count. An edge \(e=uv\) of the simple scaffold supports one simple packet, with \(D_e\) private interior vertices, all even degree. The two port parities of a packet agree. Assume the following local witnesses:

* For an odd-port packet, one simple \(u\)-\(v\) path plus at most \(\lfloor D_e/2\rfloor\) cycles.
* For an even-port packet, either a closed decomposition into at most \(\lfloor D_e/2\rfloor\) cycles, or, if \(D_e\) is odd, **both** a closed decomposition into at most \((D_e+1)/2\) cycles and an opening with two edge-disjoint simple \(u\)-\(v\) paths plus at most \((D_e-1)/2\) cycles.

Build a compressed graph \(K\): an odd packet becomes a single edge, a cheap closed even packet disappears, and each remaining even packet becomes the direct edge \(uv\) and the length-two route \(u-w_e-v\), with a private new vertex \(w_e\). Call the latter a triangle packet in \(K\), and let their number be \(s\). Because there is one packet per scaffold edge, \(K\) is simple. Triangle packets contribute two at each endpoint, and all odd-port packets in the actual graph contribute one to hub parity, so \(K\) is Eulerian. It has \(n+s\) vertices.

In a simple cycle decomposition of \(K\), the length-two route at \(w_e\) is used as a unit. If both compressed routes of a single triangle packet lie in the same simple cycle, the cycle is necessarily the three-edge triangle \(u-w_e-v-u\). Drop that cycle and use the closed witness instead, paying at most one cycle more than the \((D_e-1)/2\) budget assigned to its local remainder. If the two routes lie in different compressed cycles, use the opening and replace them by the two actual paths. The paths are not assumed internally disjoint **within** their packet, so this distinction is necessary. After excluding closed packet triangles, any one compressed cycle uses at most one path from each packet. The hub cycle has no repeated vertex and the used interiors of distinct packets are disjoint, so its lift is simple. Every edge is covered exactly once, and different cycles are allowed to share vertices.

Consequently, writing \(c(G)\) for the minimum number of cycles in the actual inflation,
\[
 c(G)\le c(K)+
 \sum_{e\ {\rm represented\ by\ a\ triangle}}\frac{D_e-1}{2}
 +\sum_{e\ {\rm otherwise}}\left\lfloor\frac{D_e}{2}\right\rfloor .
\]
Each closed fallback spent the one compressed triangle already counted in \(c(K)\). If \(c(K)\le\lfloor(n+s-1)/2\rfloor\), the right side is at most \(\lfloor(n+\sum_eD_e-1)/2\rfloor\). There is no required equality or graph-minor relation between \(K\) and \(G\).

For example, consider two triangles meeting at an interior vertex \(x\), with port \(u\) in one and \(v\) in the other. The natural two port paths share \(x\), so their combined use in the same compressed triangle would not lift to a simple cycle. The closed fallback uses the two original triangles within the claimed budget. The replay explicitly includes this case.

## Sources of local and global certificates

For an odd packet, add a private degree-two cap vertex making a new \(u\)-\(v\) path. A Hajós decomposition of the cap on \(D_e+3\) vertices has at most \(\lfloor(D_e+2)/2\rfloor\) cycles. Remove the cap path from its cycle to extract one physical port path, leaving at most \(\lfloor D_e/2\rfloor\) cycles. This is valid **whether or not \(uv\) already exists**.

For an even packet, a local Hajós witness already gives the required cheap closed decomposition when \(D_e\) is even. For odd \(D_e\), if \(uv\) is present, split its own simple cycle into that edge and its complementary path. If \(uv\) is absent, the [triangle cap](cauchy_hajos_triangle_caps_packet_pathwidth_20261211.md) either saves one closed cycle or certifies the opening (in this case even with one fewer local cycle than needed). The closed budget when an opening is used is from the original packet. The packet and its caps are all covered by [Fuchs–Gellert–Heinrich's pathwidth-six theorem](https://arxiv.org/abs/1705.07066) under the width hypotheses: add both ports to all bags if necessary, then attach a fresh cap bag, or simply put the cap vertex in an existing common-port bag. The local certificates also follow for any planar packet whose ports are cofacial, since its cap is planar.

For a planar scaffold, put each dummy length-two route alongside its edge in a thin neighborhood of that edge. Deletions and these local triangles preserve planarity, so the theorem of [Jiang and Seyffarth on simple even planar graphs](https://www.sciencedirect.com/science/article/pii/0012365X9290610R) applies to \(K\). If instead the scaffold has a path decomposition of width at most five, insert one consecutive copy of a bag containing the edge's endpoints, extended by \(w_e\), for each added triangle. This raises width by at most one, so the pathwidth-six theorem applies. More generally, for a width-six scaffold it suffices that each compressed triangle edge can be assigned a common-endpoint bag of size at most six in a width-six decomposition. Disconnected cases have the same bound by applying any connected version componentwise, counting isolated vertices as zero-cycle components.

As a nonplanar family of unbounded treewidth, take planar square grids, use single direct odd edges around the outside boundary, and inflate the other scaffold edges to \(K_5\) packets with two chosen ports. The boundary odd subgraph is an even cycle and the interior packets are even degree. The inflated graph contains each \(K_5\), and contains the whole grid as a subgraph via the real port edges; the case is outside a final-graph planarity or bounded-width argument.

## Replay

The checker enumerates **6,989** Eulerian design assignments on one through four hubs with six packet types (including a direct odd packet with zero interior credit and the shared-interior even packet). It computes a minimum physical simple-cycle partition of the compressed graph, lifts it, verifies **32,004** actual simple cycles edge by edge, and includes **3,813** local fallbacks for the shared-interior type.

```js
const key=(u,v)=>u<v?u+','+v:v+','+u;
const pairs=n=>Array.from({length:n},(_,u)=>Array.from({length:n-u-1},(_,i)=>[u,u+i+1])).flat();
function macro(n,P,t){
 const E=[],V=Array.from({length:n},()=>[]),marks=[];let N=n;
 function edge(u,v,i,b){const z=E.length;E.push([u,v]);V[u].push([v,z]);V[v].push([u,z]);marks.push([i,b]);}
 P.forEach(([u,v],i)=>{
  if(t[i]===1)edge(u,v,i,0);
  if(t[i]===2){let w=N++;V[w]=[];edge(u,v,i,0);edge(u,w,i,1);edge(w,v,i,1);}
 });
 const Cs=E.map(()=>[]);
 for(let s=0;s<N;s++)(function walk(u,seen,seq,es,m){
  for(const [v,e] of V[u]){
   if(v===s&&es.length>=2&&seq[1]<u){
    const M=m|1<<e,o={s:seq,e:[...es,e],M};
    for(const k of o.e)Cs[k].push(o);
   }
   if(v>s&&!(seen>>v&1))walk(v,seen|1<<v,[...seq,v],[...es,e],m|1<<e);
  }
 })(s,1<<s,[s],[],0);
 const cache=new Map([[0,[0,null]]]);
 function best(mask){
  if(cache.has(mask))return cache.get(mask);
  const first=31-Math.clz32(mask&-mask);let ans=[Infinity,null];
  for(const c of Cs[first])if((c.M&mask)===c.M){
   const x=1+best(mask^c.M)[0];if(x<ans[0])ans=[x,c];
  }
  cache.set(mask,ans);return ans;
 }
 let mask=(1<<E.length)-1,C=[];
 while(mask){const c=best(mask)[1];if(!c)throw Error('macro not Eulerian');C.push(c);mask^=c.M;}
 return {N,marks,C};
}
function run(){
 let configurations=0,lifted=0,localFallback=0,nonlocal=0;
 for(let n=1;n<=4;n++){
  const P=pairs(n),cb=new Map();
  for(let code=0;code<6**P.length;code++){
   let z=code,par=0;const types=P.map(([u,v])=>{const t=z%6;z=Math.floor(z/6);
    if(t===1||t===2)par^=(1<<u)|(1<<v);return t;});
   if(par)continue;
   configurations++;
   const t=types.map(x=>x===1||x===2?1:x===3||x===4?2:0),k=t.join('');
   if(!cb.has(k))cb.set(k,macro(n,P,t));
   const {N,marks,C}=cb.get(k);
   if(C.length>Math.floor((N-1)/2))throw Error('small compressed bound');
   let D=n;const G=new Set(),out=[];
   const add=(P,c)=>{for(let j=1;j<P.length;j++)G.add(key(P[j-1],P[j]));if(c)G.add(key(P.at(-1),P[0]));};
   const Q=types.map((x,i)=>{
    const [u,v]=P[i],path=[],local=[],closed=[];
    if(x===1){const a=D++,b=D++;path.push([u,v]);local.push([u,a,b]);}
    if(x===2){const a=D++;path.push([u,a,v]);}
    if(x===3){const a=D++;path.push([u,v],[u,a,v]);closed.push([u,a,v]);}
    if(x===4){const a=D++,b=D++,w=D++;path.push([u,w,v],[u,a,w,b,v]);closed.push([u,a,w],[v,b,w]);}
    if(x===5){const a=D++,b=D++;local.push([u,a,v,b]);}
    path.forEach(p=>add(p,false));local.forEach(p=>add(p,true));out.push(...local);
    return {path,closed};
   });
   for(const c of C){
    const I=[...new Set(c.e.map(i=>marks[i][0]))];
    if(I.length===1&&t[I[0]]===2){out.push(...Q[I[0]].closed);if(types[I[0]]===4)localFallback++;continue;}
    const hubs=c.s.map((u,i)=>[u,i]).filter(([u])=>u<n);
    const points=[];
    for(let j=0;j<hubs.length;j++){
     const [u,at]=hubs[j],[v,bt]=hubs[(j+1)%hubs.length];
     const [i,branch]=marks[c.e[at]];
     const path=Q[i].path[branch], dir=path[0]===u?path:[...path].reverse();
     if(dir[0]!==u||dir.at(-1)!==v||((at+1)%c.s.length!==bt&&branch!==1))throw Error('route');
     if(types[i]===4)nonlocal++;
     points.push(...dir.slice(0,-1));
    }
    out.push(points);
   }
   const seen=new Set();for(const C of out){
    if(C.length<3||new Set(C).size!==C.length)throw Error('not simple');
    C.forEach((u,i)=>{const k=key(u,C[(i+1)%C.length]);if(!G.has(k)||seen.has(k))throw Error('coverage');seen.add(k);});
    lifted++;
   }
   if(seen.size!==G.size||out.length>Math.floor((D-1)/2))throw Error('budget');
  }
 }
 return {configurations,lifted,localFallback,nonlocal};
}
console.log(run());
```
