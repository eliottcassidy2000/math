# Nine vertex phases suffice only by tolerating two nonlifting red triangles

Continuation of [the triangle-free-target threshold](https://github.com/eliottcassidy2000/math/blob/c4af9c5e972392734a48aed4699fb6f7ffc74f09/05-knowledge/results/shannon_erdos151_triangle_free_vertex_quotient_exact_27_phases_20261212.md). Same physical board: Cayley F3^4 with directions 1,3,4,9,10,27,30,37.

The red rule may read just the two vertex phase values, but we now enforce triangle-freeness only on the lifted red graph, not on its phase graph. Then nine phases already suffice. A red triangle of phase labels that is not the image of an original triangle will be called nonlifting. The minimum count of such triangles at nine phases is **exactly two**. There are 32 admissible kernels achieving it (the 32 whose projected physical triangle lists have 48 triples); the other 18 admissible kernels do not admit even an unrestricted vertex-only palette.

For each successful kernel, there are exactly **54** possible unordered pairs of nonlifting triangles at the optimum: 36 sharing an edge and 18 vertex-disjoint. A pair meeting in one vertex never occurs. The explicit example uses linear forms with ternary codes 1 and 39 and red edges
```
[[0,1],[0,3],[0,7],[0,8],[1,3],[1,5],[1,7],[2,3],[2,5],[2,7],[3,4],[4,6],[4,8],[5,6],[6,7]]
```
Its nonlifting triangles are (0,1,3) and (0,1,7). It has 270 physical red edges. This is not a claim of a weighted optimum among these representations, nor a change in the physical 221–225 range.

## Exact replay and completeness

The physical triangles must each have at least one red pair and at least one blue pair in their images. The other phase triples carry only a soft bound. When the allotted nonlifting quota has been filled, a soft triple with two red edges forces its last edge blue. Count already completed soft triples after each propagation; once red, always red, so the pruning is exact. On an unhit positive triple, branch on its first red edge, setting prior candidate edges blue in each later branch. If every positive clause has been hit, all still unset edges can be blue. At quota two, exactly two soft triples must already be present (quota one was impossible); adding any further red edges cannot delete or change their identities. Therefore recording those two triples and closing the branch counts every possible pair even without enumerating all completions.

The phase enumeration has 5,192 search nodes at quota zero, 18,744 at quota one, 4,240 to obtain the successful-kernel witnesses at quota two, and 57,505 for the exhaustive optimum support census. Kernel names are the zero sets of two independent covectors, so changes of basis do not double-count.

```js
function ghosts(cap, exhaust=false){
 const S=[1,3,4,9,10,27,30,37],r=4,V=Array.from({length:81},(_,x)=>Array.from({length:r},(_,i)=>Math.floor(x/3**i)%3));
 const id=A=>A.reduce((s,x,i)=>s+((x%3+3)%3)*3**i,0),sum=(a,b,t=1)=>id(V[a].map((x,i)=>x+t*V[b][i])),dot=(a,b)=>V[a].reduce((s,x,i)=>s+x*V[b][i],0)%3;
 const edge=new Set(S.flatMap(x=>[x,sum(0,x,-1)])),T=[];
 for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(edge.has(sum(i,j,-1)))for(let k=j+1;k<81;k++)if(edge.has(sum(i,k,-1))&&edge.has(sum(j,k,-1)))T.push([i,j,k]);
 const reps=V.map((v,i)=>v.find(x=>x)===1?i:0).filter(Boolean), kernels=new Set(), data=[];
 for(const a of reps)for(const b of reps)if(a<b){
  const P=V.map((_,i)=>dot(a,i)+3*dot(b,i));const key=P.flatMap((x,i)=>x===0?[i]:[]).join(",");
  if(kernels.has(key)||S.some(x=>!P[x]))continue;kernels.add(key);
  const triples=[...new Map(T.map(t=>{const z=t.map(i=>P[i]).sort((a,b)=>a-b);return [z.join(),z];})).values()];
  data.push({a,b,triples});
 }

 function edgeSolve(T){const patterns=new Map();
 const P=Array.from({length:9},()=>Array(9));let m=0;
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)P[a][b]=P[b][a]=1n<<BigInt(m++);
 function tg(t){let z=0n;for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)if(t[a]!==t[b])z|=P[t[a]][t[b]];return z;}
 const Y=T.map(tg),N=[],G=[];for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++){const z=tg([a,b,c]);(Y.includes(z)?N:G).push(z);}
 let nd=0;
 function go(R,B){
   nd++;let changed=true,cand,best;while(changed){
    changed=false;let U=R|B;best=4;cand=0n;
    for(const t of Y)if(!(t&R)){const u=t&~B;if(!u)return null;
     if(!(u&(u-1n))){R|=u;changed=true;}
     else {const n=(u&(u-1n))&((u&(u-1n))-1n)?3:2;if(n<best){best=n;cand=u;}}
    }
    for(const t of N)if(!(t&B)){const u=t&~R;if(!u)return null;
     if(!(u&(u-1n))){B|=u;changed=true;}
    }
    const g=G.filter(t=>(t&R)===t).length;
    if(g>cap)return null;
    if(g===cap)for(const t of G)if(!(t&B)&&(t&R)!==t){const u=t&~R;if(!(u&(u-1n))){B|=u;changed=true;}}
    if(R&B)return null;
   }
   if(!cand){
      if(!exhaust)return R;
      const g=G.flatMap((t,i)=>(t&R)===t?[i]:[]);
      if(g.length===2){const A=G[g[0]],B=G[g[1]],s=A&B;const k=g.join(",");
       if(!patterns.has(k))patterns.set(k,s!==0n?"edge":P.some(u=>{const k=u.reduce((z,w)=>z|(w??0n),0n);return (k&A)&&(k&B);})?"vertex":"disjoint");}
      return null;
    }
   for(let c=cand;c;c&=c-1n){const a=c&-c,g=go(R|a,B);if(g!==null)return g;B|=a;}
   return null;
 }
 const x=go(0n,0n);return {nd,patterns:[...patterns.values()].reduce((A,x)=>(A[x]=(A[x]??0)+1,A),{}),ghost:x===null?null:G.filter(t=>(t&x)===t).length,edges:x===null?null:P.flatMap((u,i)=>u.flatMap((b,j)=>j>i&&(b&x)?[[i,j]]:[]))};
 }
 const X=data.map(({a,b,triples})=>({a,b,t:triples.length,...edgeSolve(triples)}));
 return {total:X.length,nd:X.reduce((s,x)=>s+x.nd,0),counts:[...new Set(X.map(x=>x.t))].map(t=>[t,X.filter(x=>x.t===t).length,X.filter(x=>x.t===t&&x.edges).length]),sols:X.filter(x=>x.edges),patterns:X.map(x=>[x.a,x.b,x.t,x.patterns])};
}
const q0=ghosts(0),q1=ghosts(1),q2=ghosts(2),all=ghosts(2,true);
if(q0.nd!==5192||q0.sols.length||q1.nd!==18744||q1.sols.length||q2.sols.length!==32||all.nd!==57505)throw Error("bad totals");
for(const [a,b,t,P] of all.patterns)
 if(t===48 ? (P.edge!==36||P.disjoint!==18||P.vertex) : Object.keys(P).length) throw Error("bad support types");
```

## Weighted follow-through: two different Pareto points

The exact minimum red budget for a nine-phase vertex-only rule (allowing any number of nonlifting triangles) is **234**. If the target is allowed only the optimal two nonlifting triangles, the exact minimum rises to **243**. These are restricted minima, not the unrestricted 221–225 search. Each phase-pair class contains a multiple of nine physical edges, so it suffices to exclude respectively 225 and 234. The weighted replay below attaches to each red variable exactly the size of its physical fiber. The bound is monotone under forcing red edges, so the original exhaustive search remains valid. At the lower budgets it visits 133,187 and 47,331 nodes respectively, with no witness. At 234 without the quota it finds 16 successful kernels; at 243 with quota two it finds four. The first witness at the two points reads

```
{"a":1,"b":39,"t":48,"nd":145,"weight":234,"ghost":8,"edges":[[0,1],[0,2],[0,5],[0,7],[1,5],[1,7],[2,5],[2,7],[3,4],[3,6],[3,8],[4,6],[4,8],[6,8]]}
{"a":3,"b":64,"t":48,"nd":121,"weight":243,"ghost":2,"edges":[[0,1],[0,3],[0,5],[0,8],[1,2],[1,4],[2,3],[2,5],[2,6],[3,4],[3,8],[4,5],[5,6],[6,7],[7,8]]}
```

```js
function ghosts(cap,budget){
 const S=[1,3,4,9,10,27,30,37],r=4,V=Array.from({length:81},(_,x)=>Array.from({length:r},(_,i)=>Math.floor(x/3**i)%3));
 const id=A=>A.reduce((s,x,i)=>s+((x%3+3)%3)*3**i,0),sum=(a,b,t=1)=>id(V[a].map((x,i)=>x+t*V[b][i])),dot=(a,b)=>V[a].reduce((s,x,i)=>s+x*V[b][i],0)%3;
 const edge=new Set(S.flatMap(x=>[x,sum(0,x,-1)])),T=[];
 for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(edge.has(sum(i,j,-1)))for(let k=j+1;k<81;k++)if(edge.has(sum(i,k,-1))&&edge.has(sum(j,k,-1)))T.push([i,j,k]);
 const reps=V.map((v,i)=>v.find(x=>x)===1?i:0).filter(Boolean), kernels=new Set(), data=[];
 for(const a of reps)for(const b of reps)if(a<b){
  const P=V.map((_,i)=>dot(a,i)+3*dot(b,i));const key=P.flatMap((x,i)=>x===0?[i]:[]).join(",");
  if(kernels.has(key)||S.some(x=>!P[x]))continue;kernels.add(key);
  const triples=[...new Map(T.map(t=>{const z=t.map(i=>P[i]).sort((a,b)=>a-b);return [z.join(),z];})).values()];
  data.push({a,b,triples,P});
 }

 function edgeSolve(T, phase){
 const P=Array.from({length:9},()=>Array(9));let m=0;
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)P[a][b]=P[b][a]=1n<<BigInt(m++);
 function tg(t){let z=0n;for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)if(t[a]!==t[b])z|=P[t[a]][t[b]];return z;}
 const Y=T.map(tg),N=[],G=[];
 const E=new Map();for(let i=0;i<81;i++)for(const s of S){const a=phase[i],b=phase[sum(i,s)],e=P[a][b];E.set(e,(E.get(e)??0)+1);}
 function weight(R){let c=0;for(let U=R;U;U&=U-1n)c+=E.get(U&-U)??0;return c;}for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++){const z=tg([a,b,c]);(Y.includes(z)?N:G).push(z);}
 let nd=0;
 function go(R,B){
   nd++;let changed=true,cand,best;while(changed){
    changed=false;let U=R|B;best=4;cand=0n;
    for(const t of Y)if(!(t&R)){const u=t&~B;if(!u)return null;
     if(!(u&(u-1n))){R|=u;changed=true;}
     else {const n=(u&(u-1n))&((u&(u-1n))-1n)?3:2;if(n<best){best=n;cand=u;}}
    }
    for(const t of N)if(!(t&B)){const u=t&~R;if(!u)return null;
     if(!(u&(u-1n))){B|=u;changed=true;}
    }
    if(weight(R)>budget)return null; const g=G.filter(t=>(t&R)===t).length;
    if(g>cap)return null;
    if(g===cap)for(const t of G)if(!(t&B)&&(t&R)!==t){const u=t&~R;if(!(u&(u-1n))){B|=u;changed=true;}}
    if(R&B)return null;
   }
   if(!cand)return R;
   for(let c=cand;c;c&=c-1n){const a=c&-c,g=go(R|a,B);if(g!==null)return g;B|=a;}
   return null;
 }
 const x=go(0n,0n);return {nd,weight:x===null?null:weight(x),ghost:x===null?null:G.filter(t=>(t&x)===t).length,edges:x===null?null:P.flatMap((u,i)=>u.flatMap((b,j)=>j>i&&(b&x)?[[i,j]]:[]))};
 }
 const X=data.map(({a,b,triples,P})=>({a,b,t:triples.length,...edgeSolve(triples,P)}));
 return {total:X.length,nd:X.reduce((s,x)=>s+x.nd,0),counts:[...new Set(X.map(x=>x.t))].map(t=>[t,X.filter(x=>x.t===t).length,X.filter(x=>x.t===t&&x.edges).length]),sols:X.filter(x=>x.edges)};
}
const checks=[[84,225,0,133187],[84,234,16,91552],[2,234,0,47331],[2,243,4,44306]];
for(const [cap,budget,success,nodes] of checks){const g=ghosts(cap,budget);if(g.sols.length!==success||g.nd!==nodes)throw Error("bad weighted threshold");}
```
