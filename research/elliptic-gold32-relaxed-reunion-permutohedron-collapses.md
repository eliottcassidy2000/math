# The relaxed Gold32 reunion complexes collapse

[Euler's first-relaxation graphs](https://github.com/eliottcassidy2000/math/blob/fe1f86d535406ca7feb40b671b44c0c602b699f4/research/euler-gold32-one-step-relaxed-order-graphs.md) are connected. Fill every ambient permutohedron face all of whose orders obey the same one-extra-plane-step cap. These three induced face complexes are in fact **collapsible**. This is stronger than connectivity or vanishing first homology and says nothing about unrelated final masks.

| Start | Face counts by dimension | Free collapse pairs by lower dimension |
| ---: | --- | --- |
| 55 | 236, 568, 489, 182, 27, 1 | 235, 333, 156, 26, 1 |
| 56 | 118, 245, 170, 46, 4 | 117, 128, 42, 4 |
| 57 | 78, 149, 90, 19, 1 | 77, 72, 18, 1 |

All three replays leave one vertex. In dimension two the faces are commutation squares and braid hexagons: the counts are (441,48), (146,24), and (72,18). Their boundary ranks over F₂ are 333, 128 and 72, exactly the respective cycle-space dimensions. The collapse additionally shows the full complex is contractible, not just homologically trivial.

The graph metric tells a different story. In each connected relaxed graph there are pairs with no ambient shortest swap path inside the allowed orders. The maximum additional distance is **two swaps** in every graph and the maximum stretch is **two**, over 960, 264 and 144 distorted unordered pairs, respectively. For example from the 57 start, move between the core orders (340,543,782,1564,603,1865) and (340,782,1564,543,603,1865). The ambient distance is two but the allowed distance is four. This separates topological coherence from exact local motion, as in the [atlas's square/hexagon and pentagon comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

## Face certificate

A face is an ordered partition of named labels into contiguous blocks in the order word. Its dimension is the number of labels minus the number of blocks. It has the product of the block factorials as its number of vertices. Thus one can enumerate all separator patterns, group the allowed vertices by the resulting unordered sets inside blocks, and retain a face exactly when its group has the full factorial size. A facet splits one block into an ordered pair of nonempty parts. The replay deletes a face and its sole cofacet whenever the latter is maximal, descending in dimension; a deleted pair is an elementary free-face collapse.

```js
const answer=(()=>{
const old={"10":[{"u":"773712616787083109093869600"}],"11":[{"u":"618975129390798623729518624"}],"12":[{"u":"773717634301471158091909152"}],"13":[{"u":"604707329307578483871234"}],"14":[{"u":"604707329307578483871298"}]};
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}


const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);


const f=1141,Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function climb(a,k){
 const T=R.filter(([i,m])=>pop(m&~a)<=k-pop(a)),Q=[a],seen=new Set(Q);
 let max=0,masks=[],fam=new Set();
 for(let j=0;j<Q.length;j++){const w=Q[j],X=F(w);
 if(X.length>=max){if(X.length>max){max=X.length;masks=[];fam.clear();}masks.push(w);fam.add(X.join(","));}
 for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {max,masks,fam:fam.size};
}
let c=climb(BigInt(old[13][0].u),16),d=climb(BigInt(old[14][0].u),17);
if(c.masks.length!==1||d.masks.length!==1)throw Error("baseline");

const e=climb(d.masks[0],18);if(e.masks.length!==1)throw Error("57");

const P=[c.masks[0],d.masks[0],e.masks[0]],ref=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]],w=climb(P[2],24).masks[0];
function structural(start,v){
 const labels=B.filter((_,i)=>((w&~start)>>BigInt(i)&1n)!==0n),bits=[];for(let x=w&~start;x;x&=x-1n)bits.push(x&-x);
 const Q=[start];for(const b of bits)Q.push(...Q.map(z=>z|b));
 const def=Q.map((z,i)=>v[pc(i)]-18-F(z).length);
 const tab=[];function go(S,m,sum,pk){if(S.length===bits.length){tab.push({S,sum,pk});return;}for(let j=0;j<bits.length;j++)if(!(m>>j&1)){const z=m|1<<j;go([...S,j],z,sum+def[z],Math.max(pk,def[z]));}}
 go([],0,0,0);
 let M=Math.min(...tab.map(x=>x.sum));
const V=tab.filter(x=>x.sum<=M+1).map(x=>x.S),n=bits.length;
function key(s,g){let r=[],a=0;for(let j=0;j<n;j++)if(j===n-1||!(g>>j&1)){r.push(s.slice(a,j+1).sort((a,b)=>a-b));a=j+1;}return r;}
const Fv=Array.from({length:n},()=>[]), lookup=new Map(),Fct=[1];for(let i=1;i<=n;i++)Fct[i]=i*Fct[i-1];
for(let g=0;g<1<<(n-1);g++){
 const buckets=new Map();for(const s of V){const r=key(s,g),k=JSON.stringify(r);if(!buckets.has(k))buckets.set(k,[r,0]);buckets.get(k)[1]++;}
 for(const [k,[r,m]] of buckets)if(m===r.reduce((a,t)=>a*Fct[t.length],1)){const d=pc(g),idx=Fv[d].length;Fv[d].push({r,k,co:new Set(),fa:[],live:true,d,idx});lookup.set(k,Fv[d][idx]);}
}
for(let d=1;d<n;d++)for(const v of Fv[d])for(let j=0;j<v.r.length;j++){
 const a=v.r[j];for(let b=1;b<(1<<a.length)-1;b++){
  const s=[...v.r.slice(0,j),a.filter((_,k)=>b>>k&1),a.filter((_,k)=>!(b>>k&1)),...v.r.slice(j+1)],t=lookup.get(JSON.stringify(s));
  if(!t||t.d!==d-1)throw Error('missing facet');
  v.fa.push(t);t.co.add(v);
 }
}
const ranks=[0];for(let d=1;d<n;d++){const M=new Map();for(const v of Fv[d]){let z=v.fa.reduce((s,t)=>s|1n<<BigInt(t.idx),0n);while(z){const b=z&-z;if(!M.has(b)){M.set(b,z);break;}z^=M.get(b);}}ranks.push(M.size);}
const fvec=Fv.map(x=>x.length),betti=fvec.map((x,i)=>x-ranks[i]-(ranks[i+1]||0));
const removed=Array(n).fill(0);
function kill(v){if(!v.live)throw Error("already deleted");v.live=false;for(const w of v.fa)w.co.delete(v);}
for(let d=n-2;d>=0;d--){let flag=true;while(flag){flag=false;for(const v of Fv[d])if(v.live&&v.co.size===1){const w=v.co.values().next().value;if(w.co.size)continue;kill(w);kill(v);removed[d]++;flag=true;}}}
return {fvec,betti,removed,remain:Fv.map(x=>x.filter(t=>t.live).length)};

 function structure(TT){
 const codes=new Set(TT.map(x=>x.S.join(""))),rel=[];
 for(let i=0;i<bits.length;i++)for(let j=0;j<bits.length;j++)if(i!==j&&TT.every(({S})=>S.indexOf(i)<S.indexOf(j)))rel.push([i,j]);
 let reduct=rel.filter(([i,j])=>!rel.some(([a,b])=>a===i&&b!==j&&rel.some(([c,d])=>c===b&&d===j)));
 let hull=tab.filter(({S})=>rel.every(([i,j])=>S.indexOf(i)<S.indexOf(j)));
 let comps=[],todo=new Set(codes);
 while(todo.size){
 const s=todo.values().next().value,Q=[s];todo.delete(s);
 for(let i=0;i<Q.length;i++)for(let j=0;j<bits.length-1;j++){let v=Q[i].split("");[v[j],v[j+1]]=[v[j+1],v[j]];let x=v.join("");if(todo.delete(x))Q.push(x);}
 comps.push(Q.length);
 }
 const prefixes=new Set([0]);for(const {S} of TT)S.reduce((m,i)=>{let x=m|1<<i;prefixes.add(x);return x;},0);
 const hist={};for(const {pk} of TT)hist[pk]=(hist[pk]||0)+1;
 return {n:TT.length,hull:hull.length,comps,red:reduct.map(x=>x.map(j=>labels[j])),hist,codes:TT.map(x=>x.S.map(j=>labels[j])).slice(0,10),isClosed:[...prefixes].every(x=>[...prefixes].every(y=>prefixes.has(x|y)&&prefixes.has(x&y)))};
 }
 return {labels,M,H,T:structure(T),U:structure(T.filter(x=>x.pk===H))};
}
return P.map((x,i)=>structural(x,ref[i]));
})();
if(JSON.stringify(answer)!=="[{\"fvec\":[236,568,489,182,27,1,0,0],\"betti\":[1,0,0,0,0,0,0,0],\"removed\":[235,333,156,26,1,0,0,0],\"remain\":[1,0,0,0,0,0,0,0]},{\"fvec\":[118,245,170,46,4,0,0],\"betti\":[1,0,0,0,0,0,0],\"removed\":[117,128,42,4,0,0,0],\"remain\":[1,0,0,0,0,0,0]},{\"fvec\":[78,149,90,19,1,0],\"betti\":[1,0,0,0,0,0],\"removed\":[77,72,18,1,0,0],\"remain\":[1,0,0,0,0,0]}]")throw Error("collapse");
console.log(answer);
```

## Graph metric certificate

The auxiliary replay uses the same arithmetic prefix (through the three seeds). Replace the structural suffix with the one below. Distances within each allowed graph are by breadth-first search and ambient distances are inversion counts in the order of the other endpoint.

```js
const P=[c.masks[0],d.masks[0],e.masks[0]],ref=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]],w=climb(P[2],24).masks[0];
function structural(start,v){
 const labels=B.filter((_,i)=>((w&~start)>>BigInt(i)&1n)!==0n),bits=[];for(let x=w&~start;x;x&=x-1n)bits.push(x&-x);
 const Q=[start];for(const b of bits)Q.push(...Q.map(z=>z|b));
 const def=Q.map((z,i)=>v[pc(i)]-18-F(z).length);
 const tab=[];function go(S,m,sum,pk){if(S.length===bits.length){tab.push({S,sum,pk});return;}for(let j=0;j<bits.length;j++)if(!(m>>j&1)){const z=m|1<<j;go([...S,j],z,sum+def[z],Math.max(pk,def[z]));}}
 go([],0,0,0);
 let M=Math.min(...tab.map(x=>x.sum));
 function topo(delta){
 const V=tab.filter(x=>x.sum<=M+delta).map(x=>x.S.join("")), I=new Map(V.map((v,i)=>[v,i])), W=V.map(s=>s.split("").map(Number));
 const adj=V.map(()=>[]),ei=new Map();
 function swap(s,i){return s.slice(0,i)+s[i+1]+s[i]+s.slice(i+2);}
 function edge(u,v){return Math.min(u,v)*V.length+Math.max(u,v);}
 for(let i=0;i<V.length;i++)for(let j=0;j<bits.length-1;j++){const k=I.get(swap(V[i],j));if(k===undefined)continue;adj[i].push(k);if(i<k)ei.set(edge(i,k),ei.size);}
 const basis=new Map(),faces=[0,0],seen=new Set();
 function ring(v,moves,t){const C=[v];let s=V[v],m=0n;
 for(const j of moves){s=swap(s,j);const z=I.get(s);if(z===undefined)return; m^=1n<<BigInt(ei.get(edge(C.at(-1),z)));C.push(z);}
 if(C.at(-1)!==v)throw Error("not closed");if(seen.has(m))return;seen.add(m);faces[t]++;
 while(m){const b=m&-m;if(!basis.has(b)){basis.set(b,m);break;}m^=basis.get(b);}
 }
 for(let v=0;v<V.length;v++)for(let i=0;i<bits.length-1;i++)for(let j=i+1;j<bits.length-1;j++){
 if(j===i+1)ring(v,[i,j,i,j,i,j],1);else ring(v,[i,j,i,j],0);
 }
 let dmax=0,excess=0,bad=0,witness=null,stretch=1;
 const pred=[],roots=[];
 function kd(a,b){const pos=[];b.forEach((x,i)=>pos[x]=i);let k=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)k+=Number(pos[a[i]]>pos[a[j]]);return k;}
 for(let i=0;i<V.length;i++){
 const d=V.map(()=>-1),Q=[i];d[i]=0;
 for(let j=0;j<Q.length;j++)for(const j1 of adj[Q[j]])if(d[j1]<0){d[j1]=d[Q[j]]+1;Q.push(j1);}
 roots.push(Q.length);if(i===0)for(let k=0;k<V.length;k++)pred[k]=adj[k].find(j=>d[j]===d[k]-1);
 for(let j=i+1;j<V.length;j++)if(d[j]>=0){const a=d[j],b=kd(W[i],W[j]);dmax=Math.max(a,dmax);if(a>b)bad++;if(a-b>excess){excess=a-b;witness=[W[i].map(x=>labels[x]),W[j].map(x=>labels[x]),a,b];}stretch=Math.max(stretch,a/b);}
 }
 let components=0;const S=new Set(V.map((_,i)=>i));while(S.size){components++;const x=S.values().next().value,Q=[x];S.delete(x);for(let j=0;j<Q.length;j++)for(const y of adj[Q[j]])if(S.delete(y))Q.push(y);}
 const rank=ei.size-V.length+components;
 let cycle=null;
 if(rank>basis.size){
 const seen2=new Set();const parent=[];const depth=[];
 for(let i=0;i<V.length;i++)if(!seen2.has(i)){const Q=[i];seen2.add(i);depth[i]=0;for(let j=0;j<Q.length;j++)for(const a of adj[Q[j]])if(!seen2.has(a)){parent[a]=Q[j];depth[a]=depth[Q[j]]+1;Q.push(a);seen2.add(a);}}
 for(let i=0;i<V.length&&!cycle;i++)for(const j of adj[i])if(i<j&&parent[j]!==i&&parent[i]!==j){
 let a=i,b=j,m=1n<<BigInt(ei.get(edge(i,j))),L=[a],R=[b];
 while(a!==b){if(depth[a]>=depth[b]){m^=1n<<BigInt(ei.get(edge(a,parent[a])));a=parent[a];L.push(a);}else{m^=1n<<BigInt(ei.get(edge(b,parent[b])));b=parent[b];R.push(b);}}
 while(m&&basis.has(m&-m))m^=basis.get(m&-m);
 if(m)cycle=[...L,...R.slice(0,-1).reverse()].map(j=>W[j].map(k=>labels[k]));
 }
 }
 return {vertices:V.length,edges:ei.size,components,faces,rankFaces:basis.size,H1:rank-basis.size,dmax,excess,bad,stretch,witness,cycle};
 }
 return [topo(0),topo(1)];

 function structure(TT){
 const codes=new Set(TT.map(x=>x.S.join(""))),rel=[];
 for(let i=0;i<bits.length;i++)for(let j=0;j<bits.length;j++)if(i!==j&&TT.every(({S})=>S.indexOf(i)<S.indexOf(j)))rel.push([i,j]);
 let reduct=rel.filter(([i,j])=>!rel.some(([a,b])=>a===i&&b!==j&&rel.some(([c,d])=>c===b&&d===j)));
 let hull=tab.filter(({S})=>rel.every(([i,j])=>S.indexOf(i)<S.indexOf(j)));
 let comps=[],todo=new Set(codes);
 while(todo.size){
 const s=todo.values().next().value,Q=[s];todo.delete(s);
 for(let i=0;i<Q.length;i++)for(let j=0;j<bits.length-1;j++){let v=Q[i].split("");[v[j],v[j+1]]=[v[j+1],v[j]];let x=v.join("");if(todo.delete(x))Q.push(x);}
 comps.push(Q.length);
 }
 const prefixes=new Set([0]);for(const {S} of TT)S.reduce((m,i)=>{let x=m|1<<i;prefixes.add(x);return x;},0);
 const hist={};for(const {pk} of TT)hist[pk]=(hist[pk]||0)+1;
 return {n:TT.length,hull:hull.length,comps,red:reduct.map(x=>x.map(j=>labels[j])),hist,codes:TT.map(x=>x.S.map(j=>labels[j])).slice(0,10),isClosed:[...prefixes].every(x=>[...prefixes].every(y=>prefixes.has(x|y)&&prefixes.has(x&y)))};
 }
 return {labels,M,H,T:structure(T),U:structure(T.filter(x=>x.pk===H))};
}
return P.map((x,i)=>structural(x,ref[i]));
```
