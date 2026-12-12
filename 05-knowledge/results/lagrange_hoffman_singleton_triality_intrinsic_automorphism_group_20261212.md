# The three Hoffman–Singleton charts are intrinsic, with 756,000 symmetries

Combine one parity half of the [physical switch](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) with its two [maximum-clique charts](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d). This gives 525 objects of three types of size 175. Between a state and a clique use membership; between unlike cliques use intersection of size one. The resulting uncolored graph has **exactly 756,000 automorphisms**, with type-preserving kernel of order 126,000 and full S_3 on the types. This complements [Hadamard's explicit S_3 action and signed return](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9): there are no further automorphisms that hide or mix the types outside that permutation action.

Every edge lies in exactly one triangle: the cross-clique edge has its unique common state by definition, and the verified chart cycle transports this property to the other edges. The replay also checks all 5,250 edges directly. Thus the same graph represents a linear three-type incidence geometry with 1,750 triples (10 through each object). All three bipartite bridges are isomorphic to the physical switch by chart cycling and the [cross-bridge certificate](https://github.com/eliottcassidy2000/math/commit/137db144d22bd133446888f633c677897263c75a).

## Intrinsic colors and group count

Forget the type labels. Join two distinct vertices in a new auxiliary graph exactly when the original graph has 20 walks of length three between them. The exact three-step multiplication finds three connected components, each of size 175, and each consists of precisely one chart. Across charts the count is never 20. Thus every automorphism globally permutes the three charts. This uses an odd walk-length read; a common-neighbor count of two alone does not identify a chart.

The type-preserving stabilizer chain has successive orbit sizes (175,10,9,4,2); their product is 126,000. To check the chain, individualize the older anchors on both sides, refine each vertex by the multiset of neighbor colors, and take a smallest nonsingleton color class for the next anchor. For each target in that class the exact search either supplies a verified vertex permutation or rules it out by branching on every target of the selected vertex. A size mismatch between refined classes is an exact exclusion. At a discrete refinement no nontrivial automorphism fixing those anchors remains. Separate searches verify the chart rotation and a transposition; alternatively the explicit S_3 certificates above suffice. Intrinsic charts then bound the quotient by S_3, making the total order exactly 6·126000.

The physical action clarifies the kernel. The original Hoffman–Singleton automorphism group has order 252,000 (see [Brouwer and Haemers' Hoffman–Singleton treatment](https://scispace.com/pdf/on-the-graphs-of-hoffman-singleton-and-higman-sims-ph3lxnd407.pdf#page=27)). Its subgroup preserving a selected switch half has index at most two and acts on that state's physical edge cliques and hence on the dual chart. This action is faithful: fixing all states fixes all physical-edge stars and thus all physical edges and vertices. The exact kernel count forces equality with that half-preserving subgroup. The finite calculation is specific to Hoffman–Singleton, not a degree-57 geometry assertion.

## Replay

The replay builds the charts from the matching search, checks the intrinsic partition, and counts all type-preserving automorphisms by orbit–stabilizer. The color refinement is only a pruning device; all positive leaves are checked against every edge.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const U=que.filter(i=>par[i]===0),k=U.length,bs=U.map((_,i)=>1n<<BigInt(i)),lookup=new Map(bs.map((b,i)=>[b,i]));
const V=U.map((a,i)=>U.reduce((s,b,j)=>i!==j&&pc(em[a]&em[b])===1?s|bs[j]:s,0n));
let found=0,common=0,max=0,walks=0;const hist={};
const CS=[];
function cliqueWalk(P,Q,anchor,s=0n){
 walks++;
 if(Q>=10){CS.push([s,anchor]);found++;if(anchor)common++;hist[Q]=(hist[Q]??0)+1;if(Q>max)max=Q;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=lookup.get(k);order.push(j);color.push(c);left^=k;B&=~(k|V[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q+color[i]<10)return;let j=order[i];cliqueWalk(P&V[j],Q+1,anchor&em[U[j]],s|bs[j]);P^=bs[j];}
}
cliqueWalk((1n<<BigInt(k))-1n,0,(1n<<BigInt(E.length))-1n);
console.log({found,common,walks,max,hist});

if(k!==175||found!==350||common!==175||max!==10)throw Error("half clique count");
const both=[CS.filter(x=>x[1]),CS.filter(x=>!x[1])];
const cc=both[0].map(([a])=>both[1].map(([b])=>+(pc(a&b)===1)));
for(let side=0;side<2;side++){
 const B=side?cc.map((_,i)=>cc.map(r=>r[i])):cc;
 const C=both[side];
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)
  if(B[i].reduce((s,x,u)=>s+x*B[j][u],0)!==(i===j?10:+(pc(C[i][0]&C[j][0])===1)))throw Error("cross Gram");
}

const P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2));
const Q=Array.from({length:n},(_,i)=>i<k?cc[i].flatMap((x,j)=>x?[j+k]:[]):cc.flatMap((r,j)=>r[i-k]?[j]:[]));

const H0=U.map((v,i)=>both[0].map(([s])=>Number(s>>BigInt(i)&1n)));
const H1=U.map((v,i)=>both[1].map(([s])=>Number(s>>BigInt(i)&1n)));
const NN=3*k,G=Array.from({length:NN},()=>[]);
for(let i=0;i<k;i++)for(let j=0;j<k;j++){
 if(H0[i][j]){G[i].push(k+j);G[k+j].push(i);}
 if(H1[i][j]){G[i].push(2*k+j);G[2*k+j].push(i);}
 if(cc[i][j]){G[k+i].push(2*k+j);G[2*k+j].push(k+i);}
}

function refine(fixed,perm){
 let a=G.map((_,i)=>Math.floor(i/k)),b=G.map((_,i)=>perm.indexOf(Math.floor(i/k)));
 fixed.forEach(([u,v],i)=>{a[u]=b[v]=i+3;});
 let old=0;
 for(;;){
  const code=new Map();
  function step(C){return G.map((r,i)=>{
   const s=C[i]+":"+r.map(j=>C[j]).sort((x,y)=>x-y).join(",");
   if(!code.has(s))code.set(s,code.size);return code.get(s);
  });}
  const aa=step(a),bb=step(b),p=code.size,c=Array(p).fill(0),d=Array(p).fill(0);
  aa.forEach(x=>c[x]++);bb.forEach(x=>d[x]++);
  if(c.some((x,i)=>x!==d[i]))return null;
  if(p===old)return [aa,bb,c];
  old=p;a=aa;b=bb;
 }
}
function cell(c){let m=c.findIndex(x=>x>1);for(let i=0;i<c.length&&m>=0;i++)if(c[i]>1&&c[i]<c[m])m=i;return m;}
function verify(p,perm){
 if(new Set(p).size!==NN||p.some((v,i)=>Math.floor(v/k)!==perm[Math.floor(i/k)])||
 G.some((r,i)=>r.some(j=>!G[p[i]].includes(p[j]))))throw Error("invalid automorphism");
}
function find(Perm,Fixed=[]){
 let nodes=0;
 function rec(fixed){
  nodes++;const h=refine(fixed,Perm);if(!h)return null;const [a,b,c]=h,m=cell(c);
  if(m<0){
   const D=new Map(b.map((z,i)=>[z,i])),p=a.map(z=>D.get(z));verify(p,Perm);return p;
  }
  const s=a.indexOf(m);
  for(let j=0;j<NN;j++)if(b[j]===m){const r=rec([...fixed,[s,j]]);if(r)return r;}
  return null;
 }
 const f=rec(Fixed);
 return {f,nodes};
}
for(const p of [[1,2,0],[0,2,1]]){const r=find(p);if(!r.f)throw Error("triality");console.log(p,r.nodes);}
const id=[0,1,2],fixed=[],orbits=[];
for(;;){
 const [a,_,c]=refine(fixed,id),m=cell(c);if(m<0)break;
 const v=a.indexOf(m);let orbit=0;
 for(let i=0;i<NN;i++)if(a[i]===m&&find(id,[...fixed,[v,i]]).f)orbit++;
 orbits.push(orbit);fixed.push([v,v]);
}
console.log(orbits,orbits.reduce((a,b)=>a*b,1));

const B2=G.map(r=>{const s=new Uint16Array(NN);for(const i of r)for(const j of G[i])s[j]++;return s;});
const B3=G.map(r=>{const s=new Uint16Array(NN);for(const i of r)for(let j=0;j<NN;j++)s[j]+=B2[i][j];return s;});
const used=new Set(),sizes=[];
for(let i=0;i<NN;i++)if(!used.has(i)){
 const a=[i];used.add(i);
 for(const u of a)for(let v=0;v<NN;v++)if(u!==v&&B3[u][v]===20&&!used.has(v)){used.add(v);a.push(v);}
 if(a.some(v=>Math.floor(v/k)!==Math.floor(i/k)))throw Error("mixed types");
 sizes.push(a.length);
}
if(String(sizes)!=="175,175,175")throw Error("intrinsic charts");
let ctri=0;
for(let i=0;i<NN;i++)for(const j of G[i])if(i<j){
 if(G[i].filter(v=>G[j].includes(v)).length!==1)throw Error("edge not in one triangle");
 ctri++;
}
if(ctri!==5250)throw Error("triangle count");

```
