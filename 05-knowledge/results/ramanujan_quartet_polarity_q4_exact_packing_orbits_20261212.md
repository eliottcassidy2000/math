# Exact polarity guard packing over F₄: 23 guards and three extremal orbits

In the [polarity comparison packing](https://github.com/eliottcassidy2000/math/commit/2be280d763a67ffe6570aaedb49437ec5f461f16), an anchor 5-cycle guards its five diagonals, and packings cannot reuse a diagonal. [Shannon's even-characteristic leave](https://github.com/eliottcassidy2000/math/commit/cfff03383869ee4086270ceae13cd90c14784098) rules out 28 guards over F₄ and gives a 23-guard witness. Here the exact maximum is **23**, leaving **45 comparisons**. There are **360 labeled optimal packings**, in **three orbits of size 120** under the full anchor-graph symmetry group. Every optimum leaves the pole incident to just one unmatched comparison, even though the overall leave is substantially bigger than the center-incidence lower bound.

The four leave coordinates below count absolute–absolute, one absolute endpoint, pole incident, and ordinary comparisons. The corresponding three entries in the right table count guards through the pole, guards through one absolute point, and guards entirely ordinary.

| Labeled optima | Symmetry orbits | Leave | Guard types |
|---:|---:|:---|:---|
| 240 | 2 | (3,16,1,25) | (7,15,1) |
| 120 | 1 | (3,18,1,23) | (7,14,2) |

This is for the particular projective polarity anchor graph, not a lower bound for arbitrary quartet-read architectures.

## Characteristic-two chart and candidate count

Normalize affine vertices to h+x, with x in the two-dimensional alternating plane, and choose its symplectic basis so the alternating form is det(x,y). Then h is x=0. Two affine vertices are adjacent exactly when det(x,y)=1. An affine nonzero vertex has a unique absolute neighbor, its direction in the alternating plane; the pole is adjacent to all absolute points. Two absolute points are never adjacent. This gives explicit candidate counts for **every** even prime power q:

* Through the pole: choose its two distinct absolute neighbors and one edge of the matching between their two nonzero affine direction fibers. There are binom(q+1,2)(q−1) guards.
* With one absolute and no pole: choose its direction and two different nonzero vertices a v,b v of that fiber. In coordinates (v,u) with det(v,u)=1, the two intervening vertices are c v+a⁻¹u and d v+b⁻¹u. Their adjacency fixes d uniquely for each of q choices of c. There are q(q+1)binom(q−1,2) guards. Without the pole there cannot be two absolute vertices in a 5-cycle, because their unique common neighbor would be the pole.
* With no absolute vertices: fix a directed edge x,y between nonzero affine points, and use x,y as basis. The cycle is x,y,z,w,v with z=x+a y and v=b x+y. Excluding repeats forces a,b nonzero. The cases a=1 and b=1 force w=x and w=y respectively, except when the two endpoints coincide, which is also invalid. If ab=1, z and v have the same direction and cannot have a common affine neighbor unless they are identical. Otherwise the two anchor equations fix w uniquely and no other collision is possible. So there are (q−2)(q−3) completions per directed edge. There are q(q²−1) such edges, and a cycle gives ten starts and orientations. The count is q(q²−1)(q−2)(q−3)/10.

At q=4 these give respectively 30, 60, and 12, agreeing with the 102 literal candidates. The three guard types cover diagonal types (1,2,2,0), (0,2,0,3), and (0,0,0,5) respectively, explaining the conversion between the two columns in the table.

## Exhaustion and symmetries

Make a vertex for each of the 102 guards, and join two if their diagonal sets are disjoint. A packing is precisely a clique. Start with Shannon's 23-guard witness. At each search node, greedily color the remaining compatibility graph using independent sets. Number colors in the order made, and visit vertices in reverse color order. When about to branch on a vertex of color c, the unprocessed candidates use at most c colors, so the clique can grow by at most c. Prune only when the current size plus c is **strictly** below the incumbent; equality branches are needed for the count. Branching partitions cliques by their last chosen vertex in that ordering. The exact code visits 3,673,890 nodes, finds no larger clique, and lists all 360 cliques at size 23.

The absolute line is recognizable from degree and the pole is the unique vertex adjacent to all absolute vertices. An automorphism fixing the five absolute points must preserve the direction fibers. The affine anchor edges between two nonzero fibers form a perfect matching: in scalar coordinates it is λ↦1/(λ det(u,v)). So the action on one fiber determines all others and must centralize the transport around triangles of fibers. On the reference fiber with direction e₁, taking the other directions e₂ and e₁+a e₂ gives the transport λ↦a⁻¹λ⁻¹. The transports for a=1 and a a generator of F₄* give two distinct transpositions, generating S₃ on the three nonzero scalars. Its centralizer on those scalars is trivial, so fixing the absolute line pointwise fixes everything. Thus there are at most 5!=120 symmetries. The 60 determinant-one matrices on the alternating plane and their Frobenius compositions supply 120 distinct permutations preserving adjacency. The replay applies all of them and gives the three orbits above, all free.

## Exact replay

```js


function field(q) {
 if([4,8,16].includes(q)){const poly={4:7,8:11,16:19}[q];return {add:(a,b)=>a^b,mul:(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;}};}
 return {add:(a,b)=>(a+b)%q,mul:(a,b)=>a*b%q};
}
function chart(q) {
 const {add,mul}=field(q), V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const n=V.length, d=(u,v)=>u.reduce((s,x,i)=>add(s,mul(x,v[i])),0),a=V.map(u=>V.map(v=>!d(u,v))), A=a.map((r,i)=>r.flatMap((x,j)=>x&&i!==j?[j]:[])),abs=a.map((r,i)=>r[i]),hub=V.findIndex(v=>v.every(x=>x===1));
 const edges=[],idx=Array.from({length:n},()=>new Int32Array(n).fill(-1)),center=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!a[u][v]){idx[u][v]=idx[v][u]=edges.length;edges.push([u,v]);center.push(A[u].find(w=>a[v][w]));}
 const C=new Map;
 for(let i=0;i<edges.length;i++){const [u,v]=edges[i],w=center[i];for(const x of A[u])if(x!==w) for(const y of A[v])if(y!==w&&y!==x&&a[x][y]){
  const P=[u,w,v,y,x],E=P.map((z,j)=>idx[z][P[(j+2)%5]]).sort((a,b)=>a-b);if(E[0]>=0)C.set(E.join(),E);
 }}
 const H=[...C.values()],I=edges.map(()=>[]);H.forEach((e,i)=>e.forEach(v=>I[v].push(i)));return {n,edges,center,H,I,abs,hub};
}
function decide(t,target){
 const {edges,H,I,abs,hub}=t,n=edges.length,typ=edges.map(([u,v])=>abs[u]&&abs[v]?0:abs[u]||abs[v]?1:u===hub||v===hub?2:3);
 const cov=new Uint8Array(n), cnt=Int32Array.from(I.map(x=>x.length)),blocked=new Uint8Array(H.length),stack=[],omit=[],budget=[3,16,1,0];let calls=0;
 function set(i){cov[i]=1;for(const j of I[i])if(!blocked[j]++)for(const z of H[j])cnt[z]--;}
 function unset(i){cov[i]=0;for(const j of I[i])if(!--blocked[j])for(const z of H[j])cnt[z]++;}
 function rec(){
  if(++calls>4e6)throw Error("cap");
  if(stack.length===target)return true;
  let v=-1,p=Infinity;
  const left=budget.slice();
  for(let i=0;i<n;i++)if(!cov[i]){
    if(!cnt[i]){left[typ[i]]--;if(left[typ[i]]<0)return false;}
    else{const a=cnt[i]+(budget[typ[i]]>0?1:0);if(a<p){v=i;p=a;}}
  }
  if(v<0)return false;
  for(const h of I[v])if(!blocked[h]){
   for(const i of H[h])set(i);stack.push(h);if(rec())return true;stack.pop();for(const i of H[h])unset(i);
  }
  if(budget[typ[v]]>0){set(v);budget[typ[v]]--;omit.push(v);if(rec())return true;omit.pop();budget[typ[v]]++;unset(v);}
  return false;
 }
 const yes=rec();
 return {yes,calls,stack,omit,guards:H.length,covers:stack.map(i=>H[i].map(j=>edges[j]))};
}


function opt(t,seed=[]){
 const G=t.H.map((h,i)=>t.H.reduce((z,k,j)=>i!==j&&h.every(x=>!k.includes(x))?z|(1n<<BigInt(j)):z,0n));
 const bit=i=>1n<<BigInt(i),ALL=(1n<<BigInt(G.length))-1n;
 const labels=new Map(G.map((_,i)=>[bit(i),i]));
 let best=seed.slice(),visits=0,count=0;const sols=[];
 function go(P,S){
  visits++;
  const order=[],bounds=[];
  let Q=P,color=0;
  while(Q){
   color++;let layer=Q;
   while(layer){
    const b=layer&-layer,i=labels.get(b);
    order.push(i);bounds.push(color);Q^=b;layer&=~(b|G[i]);
   }
  }
  for(let j=order.length-1;j>=0;j--){
   if(S.length+bounds[j]<best.length)return;
   const v=order[j];S.push(v);
   const R=P&G[v];
   if(R)go(R,S);else if(S.length>=best.length){if(S.length>best.length){best=S.slice();sols.length=0;}sols.push(S.slice().sort((a,b)=>a-b));}
   S.pop();P^=bit(v);
  }
 }
 go(ALL,[]);
 return {best,visits,H:G.length,sols};
}

function symmetry(t){
 const {add,mul}=field(4),V=[];
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)V.push([1,a,b]);
 for(let a=0;a<4;a++)V.push([0,1,a]);V.push([0,0,1]);
 const vi=new Map(V.map((v,i)=>[v.join(),i])),ei=new Map(t.edges.map((e,i)=>[e.join(),i])),hi=new Map(t.H.map((h,i)=>[h.join(),i]));
 const G=[], perms=[];
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)if(add(mul(a,d),mul(b,c))===1)
 for(let f=0;f<2;f++){
  const pi=V.map(v=>{
   let [x,y,z]=v.map(u=>f?mul(u,u):u);
   const h=x^y^z,u=x^h,w=z^h,A=mul(a,u)^mul(b,w),B=mul(c,u)^mul(d,w);
   const r=[A^h,A^B^h,B^h], lead=r.find(Boolean),inv=mul(lead,lead);
   return vi.get(r.map(k=>mul(k,inv)).join());
  });
  const psi=t.edges.map(([u,v])=>ei.get([pi[u],pi[v]].sort((a,b)=>a-b).join()));
  G.push(t.H.map(h=>hi.get(h.map(j=>psi[j]).sort((a,b)=>a-b).join())));perms.push(pi);
 }
 if(new Set(perms.map(p=>p.join())).size!==120||G.some(g=>g.some(x=>x===undefined)))throw Error("symmetry");
 return G;
}
function classify(t,S){
 const G=symmetry(t), bank=new Set(S.map(s=>s.join())), done=new Set(), out=[];
 for(const s of S)if(!done.has(s.join())){
  const R=new Set(G.map(g=>s.map(i=>g[i]).sort((a,b)=>a-b).join()));
  for(const x of R){if(!bank.has(x))throw Error("orbit");done.add(x);}
  const U=new Set(s.flatMap(i=>t.H[i]));const leave=[0,0,0,0];
  t.edges.forEach(([u,v],i)=>{if(!U.has(i))leave[t.abs[u]&&t.abs[v]?0:t.abs[u]||t.abs[v]?1:u===t.hub||v===t.hub?2:3]++;});
  out.push({length:R.size,leave,s});
 }
 return out;
}

function types(t){
 const K=[0,0,0];
 for(const h of t.H){
  const V=[...new Set(h.flatMap(j=>t.edges[j]))];
  K[V.includes(t.hub)?2:V.some(v=>t.abs[v])?1:0]++;
 }
 return K;
}
for(const q of [2,4,8]){
 const t=chart(q),want=[q*(q*q-1)*(q-2)*(q-3)/10,q*(q+1)*(q-1)*(q-2)/2,(q+1)*q*(q-1)/2];
 if(types(t).join()!==want.join())throw Error("type formula "+q);
}
const t=chart(4),seed=[0,7,11,19,23,25,33,37,40,45,48,53,58,62,66,70,74,77,80,82,86,91,97];
if(new Set(seed.flatMap(i=>t.H[i])).size!==115)throw Error("seed");
const res=opt(t,seed);
if(res.best.length!==23||res.visits!==3673890||res.sols.length!==360)throw Error("size/census");
const O=classify(t,res.sols);
if(O.length!==3||O.some(r=>r.length!==120)||O.map(r=>r.leave.join()).sort().join(";")!=="3,16,1,25;3,16,1,25;3,18,1,23")throw Error("orbits");

```
