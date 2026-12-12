# The depth-167 neutral wheel does not compress to its defect pair

[Euler's neutral-component search](https://github.com/eliottcassidy2000/math/blob/49857569c24920bbfd2a376ad4fd9a71f72b1e4e/05-knowledge/results/euler_gilbreath_shortened_wheel_neutral_components_20261212.md) gives the 320-state, two-gap plateau at cutoff 271 for the printed depth-167 wheel. [Shannon's global certificate](https://github.com/eliottcassidy2000/math/commit/f9eea3fc98be2d697fe17e7077e5a93970e12c90) separately rules out full coverage at this cutoff. Neither conclusion depends on the quotient by uncovered gaps. This note shows exactly why that quotient is not a faithful dynamics.

There are **53 distinct defect pairs**, and the physical plateau has 766 undirected neutral edges and diameter **16**. The quotient which puts an edge whenever *some* representatives are adjacent has diameter **4**. Between the labels (273,627) and (420,885), the quotient says **2** steps but the shortest physical transfer between *any* representatives takes **12**. This is the largest shortcut. From the printed state to any state with holes (420,885), the discrepancy is **3 versus 9**. Not one neutral edge keeps the defect label unchanged, so hidden states of a repeated label cannot be exchanged for free within the physical component.

Even allowing a refinement of the gap labels does not save state-space compression if future one-step options must be exact. Start with the 53 labels; refine each class by the **set** of classes represented among its neighbors. The class counts are **53 → 286 → 320**, then stable. Thus every exact quotient refining the defect read and preserving one-step outcome sets is discrete. The same counts hold if the read is the probability of moving to each class under the uniform-neighbor walk, testing probabilities as reduced fractions. So no nontrivial refinement is an exact Markov lumping of that walk either. The first assertion is a support-preserving bisimulation statement, not merely a failure of a specific numerical summary.

## Replay

Generate the neutral component with exact coverage counts and every one-prime replacement. There is no decreasing outgoing edge (the code asserts this). Distances on the quotient use one BFS per gap label, while minimum physical transfer for that pair uses **multi-source BFS from all representatives**; thus the discrepancy does not depend on choosing a particularly bad pair of representatives. Color refinement is exact because any one-step-exact refinement preserving the initial labels must also preserve every iterative signature. These are finite reconfiguration results, not a statement about prime occurrences or the smallest possible count of uncovered gaps over all wheels.

```js

const words=["169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198","199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594"];
const ref=[[[3,2],[5,4],[7,6],[11,6],[13,10],[17,8],[19,15],[23,9],[29,13],[31,9],[37,25],[41,17],[43,28],[47,3],[53,19],[59,58],[61,23],[67,58],[71,3],[73,38],[79,34],[83,58],[89,40],[97,55],[101,8],[103,52],[107,61],[109,31],[113,45],[127,81],[131,44],[137,93],[139,78],[149,126],[151,89],[157,18],[163,83],[167,17],[173,134],[179,95],[181,47],[191,116],[193,8],[197,116],[199,196],[211,67],[223,181],[227,211],[229,43],[233,162],[239,77],[241,106],[251,169],[257,12],[263,33],[269,78],[271,2],[277,206]],[[3,2],[5,2],[7,6],[11,4],[13,7],[17,9],[19,12],[23,18],[29,18],[31,24],[37,25],[41,23],[43,13],[47,30],[53,52],[59,48],[61,52],[67,39],[71,62],[73,23],[79,31],[83,62],[89,75],[97,93],[101,7],[103,25],[107,33],[109,83],[113,22],[127,58],[131,70],[137,37],[139,49],[149,123],[151,79],[157,128],[163,9],[167,2],[173,13],[179,97],[181,110],[191,21],[193,3],[197,82],[199,163],[211,164],[223,15],[227,141],[229,208],[233,40],[239,16],[241,72],[251,121],[257,74],[263,130],[269,51]]];



function neutral(k=0){
 const W=words[k],P=ref[k].filter(([p])=>p<=(k?263:271)),M=[0];for(const x of W)M.push(M.at(-1)+Number(x));
 const S=new Set(M),U=Array.from({length:M.at(-1)+1},(_,x)=>x).filter(x=>!S.has(x)),V=P.map(([p])=>{
  const T=new Set(M.map(x=>x%p)),a=Array.from({length:p},()=>[]);U.forEach((x,i)=>a[x%p].push(i));return a.map((x,j)=>T.has(j)?null:x);
 });
 let C=new Uint8Array(U.length),F=P.map(x=>x[1]);F.forEach((v,j)=>V[j][v].forEach(i=>C[i]++));
 const key=a=>String.fromCharCode(...a),Q=[[F,C]],idx=new Map([[key(F),0]]),E=[];
 for(let a=0;a<Q.length;a++){
  const [R,C]=Q[a];
  for(let j=0;j<P.length;j++){
   const old=V[j][R[j]],loss=old.reduce((s,i)=>s+(C[i]===1),0);
   for(let x=0;x<V[j].length;x++){
    if(x===R[j]||!V[j][x])continue;
    const gain=V[j][x].reduce((s,i)=>s+(!C[i]),0);
    if(loss>gain)continue;if(loss<gain)throw Error('exit');
    const Z=R.slice();Z[j]=x;let z=idx.get(key(Z));
    if(z===undefined){const D=C.slice();for(const i of old)D[i]--;for(const i of V[j][x])D[i]++;
     z=Q.length;idx.set(key(Z),z);Q.push([Z,D]);}
    if(a<z)E.push([a,z,j]);
   }
  }
 }
 const holes={};for(const [,z] of Q){let s=U.filter((_,i)=>!z[i]).join();holes[s]=(holes[s]??0)+1;}
 
 const labels=Object.keys(holes),map=new Map(labels.map((x,i)=>[x,i]));
 const ids=Q.map(([,z])=>map.get(U.filter((_,i)=>!z[i]).join()));
 const G=Q.map(()=>[]),H=labels.map(()=>new Set());
 for(const [i,j] of E){G[i].push(j);G[j].push(i);H[ids[i]].add(ids[j]);H[ids[j]].add(ids[i]);}
 function bfs(A,starts){const d=A.map(()=>Infinity),q=starts.slice();for(const i of q)d[i]=0;
  for(const i of q)for(const j of A[i])if(d[j]===Infinity){d[j]=d[i]+1;q.push(j);}return d;}
 let gap=0,fix=0,diam=0,ex,fx,nF=0,dF=0,E0=0;
 const ds0=bfs(G,[0]),dh0=bfs(H,[ids[0]]);
 labels.forEach((l,i)=>{
  const z=Q.flatMap((_,a)=>ids[a]===i?[a]:[]);const dz=bfs(G,z),dh=bfs(H,[i]);
  const sub=G.map((a,j)=>ids[j]===i?a.filter(k=>ids[k]===i):[]);
  const unseen=new Set(z);let c=0;while(unseen.size){const u=unseen.values().next().value;bfs(sub,[u]).forEach((x,j)=>{if(x<Infinity)unseen.delete(j)});c++;}
  if(c>1)nF++;dF=Math.max(dF,c);
  for(let j=0;j<labels.length;j++){const u=Q.flatMap((_,a)=>ids[a]===j?[a]:[]);const d=Math.min(...u.map(a=>dz[a]));
   if(d-dh[j]>gap){gap=d-dh[j];ex=[l,labels[j],dh[j],d];}
   if(i===ids[0]){const d0=Math.min(...u.map(a=>ds0[a]));if(d0-dh0[j]>fix){fix=d0-dh0[j];fx=[l,labels[j],dh0[j],d0];}}
  }
 });
 for(let i=0;i<G.length;i++)diam=Math.max(diam,...bfs(G,[i]));
 for(const [i,j] of E)if(ids[i]===ids[j])E0++;

 function refine(mode){
  let codes=ids.slice(),hist=[new Set(codes).size],sizes;
  for(;;){
   const names=new Map(),next=G.map((v,i)=>{
    const count=new Map();for(const j of v)count.set(codes[j],1+(count.get(codes[j])??0));
    const sig=codes[i]+':'+[...count].sort(([x],[y])=>x-y).map(([a,b])=>{
     if(!mode)return a;
     let u=b,v=G[i].length;while(v)[u,v]=[v,u%v];
     return a+'='+b/u+'/'+G[i].length/u;
    }).join(',');
    if(!names.has(sig))names.set(sig,names.size);return names.get(sig);
   });
   hist.push(names.size);
   if(names.size===hist.at(-2)){sizes={};for(const c of next)sizes[c]=(sizes[c]??0)+1;break;}
   codes=next;
  }
  return [hist,Math.max(...Object.values(sizes))];
 }
 return {boolean:refine(0),walk:refine(1),states:Q.length,pairs:labels.length,edges:E.length,sameHole:E0,diam,quotDiam:Math.max(...H.flatMap((_,i)=>bfs(H,[i]))),gap,ex,fix,fx,nF,dF};

}
const a=neutral();
if(a.states!==320||a.pairs!==53||a.edges!==766||a.diam!==16||a.quotDiam!==4||a.gap!==10||a.fix!==6||a.sameHole!==0)throw Error(JSON.stringify(a));
for(const key of ["boolean","walk"])if(String(a[key][0])!=="53,286,320,320")throw Error(key);
console.log(a);
```
