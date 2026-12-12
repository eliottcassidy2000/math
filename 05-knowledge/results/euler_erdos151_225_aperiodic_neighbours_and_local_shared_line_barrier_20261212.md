# Aperiodic 225-red selectors next to the periodic optima

[225 is sharp at a nontrivial translation period](./euler_erdos151_222_forces_trivial_translation_period_20261212.md), but how near are its periodic witnesses to actual aperiodic palettes? The answer is two shared-line changes. From the [216 optimum nine-phase palettes](https://github.com/eliottcassidy2000/math/blob/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431/05-knowledge/results/kaczynski_erdos151_optimal_phase_direction_tag_pareto_20261212.md), allow any changes on at most two marked shared-line words, while minimizing the private completion. There are precisely **2,592** new shared words of cost at most 225. All have cost 225 and trivial translation stabilizer; none was reachable with only one changed shared line. Thus each has a genuine aperiodic physical lift at the same cost. This does not lower the overall 222–225 interval.

## Exact cost, parent and translation address

The graph has 36 affine relation planes. Its 108 shared lines belong to two planes each, whereas every private line belongs to one. A shared word fixes the one/two-red status and the minority position on each of the 108 shared lines. For fixed shared words, independent minimization of the private completion of each plane gives the **exact** full red cost, equal to 216 plus the number of doubled shared lines and the sum of the local minimum private-double counts. An infeasible plane is rejected. All nine-line states in a single plane are enumerated from 6^9 words and retain the actual position registers.

The 216 seeds give distinct shared words. The 144 two-tag seeds each have eighteen new neighbors with a two-line change; the 72 three-tag seeds have none. Each new word has precisely one seed parent under these moves. The resulting size is 216+144×18=2,808, and iterating only *single*-shared-line moves with this cap adds no further states or better costs. This iteration is not a claim of closure under repeated two-line changes from the new words. The new words form two affine orbits of size 1,296 each. Every seed shared word is fixed by exactly nine translations, and every new word by just the identity; therefore every physical private completion of a new word is aperiodic regardless of its private colors.

This measures adjacency in the shared-word comparison graph and reoptimizes all private words. It is not a claim of an allowed sequence of single physical edge flips.

## Replay

The following takes the optimum enumeration as input. As in the [Hamming analysis](./euler_erdos151_optimal_225_palette_cycles_and_phase_hamming_geometry_20261212.md), from the linked tag inventory retain `{C,S,out:out.filter(x=>x.counted)}` as the result of its `run()`. The 31,201,200 double-change tests are run at depth zero only; there are 1,516,320 single-change tests. The orbit cardinalities may be checked the same way as in the Hamming note, applying each affine map to the minority physical edge and its doubled sign, not to a raw position offset.

```js

function model(r,S){
 const n=3**r,V=Array.from({length:n},(_,i)=>Array.from({length:r},(_,j)=>Math.floor(i/3**j)%3));
 const id=u=>u.reduce((s,v,j)=>s+v*3**j,0),A=V.map(v=>V.map(w=>id(v.map((x,j)=>(x+w[j])%3)))),N=V.map(v=>id(v.map(x=>(3-x)%3))),edge=Array.from({length:n},()=>new Int16Array(n).fill(-1)),EL=new Int16Array(n*S.length),EP=new Uint8Array(n*S.length),L=[],T=[];
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)edge[x][A[x][S[i]]]=edge[A[x][S[i]]][x]=n*i+x;
 EL.fill(-1);
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)if(EL[i*n+x]<0){const e=[x,A[x][S[i]],A[x][N[S[i]]]].sort((a,b)=>a-b).map(x=>i*n+x);
 e.forEach((x,j)=>{EL[x]=L.length;EP[x]=j;});L.push(e);}
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(edge[x][y]>=0)for(let z=y+1;z<n;z++)if(edge[x][z]>=0&&edge[y][z]>=0)T.push([edge[x][y],edge[x][z],edge[y][z]]);
 return {n,S,A,N,V,edge,EL,EP,L,T};
}
function tables(H){
 const l=H.L.map(t=>t.map(x=>1<<x)),T=H.T.map(t=>t.reduce((s,x)=>s|1<<x,0)),rows=Array.from({length:512},()=>[]);
 function go(i,b,c,w){
  if(i===9){for(const a of T){const v=c&a;if(!v||v===a)return;}rows[b].push(w);return;}
  const d=l[i][0]|l[i][1]|l[i][2];for(let j=0;j<3;j++){
   go(i+1,b,c|l[i][j],w|(j<<(2*i)));
   go(i+1,b|1<<i,c|(d^l[i][j]),w|(j<<(2*i)));
  }
 }
 go(0,0,0,0);return rows;
}


function localSearch(G,H,TAB,ds){
 const {A,N,V,S,n,edge,EL,EP,L}=G,P0=[];
 for(const[a,b] of [[1,3],[1,9],[3,27],[10,27]]){
  const seen=new Int8Array(n);for(let x=0;x<n;x++)if(!seen[x]){
   const X=[];for(const y of [0,b,N[b]])for(const z of [0,a,N[a]])X.push(A[x][A[y][z]]);
   X.forEach(v=>{seen[v]=1});
   const e=H.L.map(t=>t.map(q=>{const z=q%9,w=H.A[z][H.S[q/9|0]];return edge[X[z]][X[w]];}));
   P0.push({l:e.map(t=>EL[t[0]]),p:e.map(t=>t.map(z=>EP[z]))});
  }
 }
 const inc=Array.from({length:216},()=>[]);P0.forEach(({l},i)=>l.forEach(x=>inc[x].push(i)));
 const shared=inc.flatMap((a,i)=>a.length===2?[i]:[]),I=new Int16Array(216).fill(-1);shared.forEach((s,i)=>I[s]=i);
 const size=6**6,pow=Array.from({length:6},(_,i)=>6**i),tables=new Map();
 function table(mask){
  if(tables.has(mask))return tables.get(mask);
  const cost=new Int8Array(size).fill(127),word=new Int32Array(size).fill(-1);
  for(let b=0;b<512;b++){
   let c=0;for(let j=0;j<9;j++)if(b>>j&1&&!(mask>>j&1))c++;
   for(const r of TAB[b]){
    let k=0,s=0;
    for(let j=0;j<9;j++)if(mask>>j&1)k+=pow[s++]*((r>>(2*j)&3)+3*(b>>j&1));
    if(c<cost[k]){cost[k]=c;word[k]=r|(b<<18);}
   }
  }
  tables.set(mask,{cost,word});return{cost,word};
 }
 const uses=shared.map(x=>[]),P=P0.map(({l,p},f)=>{
  const face=[],mp=0;let mask=0;
  for(let j=0;j<9;j++)if(I[l[j]]>=0){
   let b=pow[face.length],k=I[l[j]],d=Array.from({length:6},(_,z)=>b*(p[j].indexOf(z%3)+3*(z/3|0)));
   face.push({k,j,d});uses[k].push({f,d});mask|=1<<j;
  }
  return {l,p,face,...table(mask)};
 });
 const dot=(a,b)=>V[a].reduce((s,x,i)=>s+x*V[b][i],0)%3;
 const forms=ds.out.map(x=>[x.i,x.j,x.witnesses]);
 const seen=new Set(),Q=[],counts={},child={},green={};let min=10,witness;
 function push(X,value,depth){const key=X.join("");if(seen.has(key))return;seen.add(key);Q.push({X,value,depth});}
 for(const [a,b,ws] of forms)for(const w of ws){
  const X=shared.map(k=>{const ids=L[k],cl=ids.map(e=>+(w[9*(e/n|0)+dot(a,e%n)+3*dot(b,e%n)]==="1")), nn=cl.reduce((a,b)=>a+b,0);return cl.indexOf(nn===1?1:0)+(nn===1?0:3);});
  push(X,9,0);
 }
 let single=0,double=0;
 for(let v=0;v<Q.length&&v<20000&&!witness;v++){
  const {X,value,depth}=Q[v];
  const key=P.map(y=>y.face.reduce((s,{k,d})=>s+d[X[k]],0));
  const old=key.map((z,i)=>P[i].cost[z]);let cn=old.reduce((s,z)=>s+z,0)+X.filter(x=>x>=3).length;
  if(cn!==value)throw Error([v,cn,value]);
  function accept(move,delta){
   const p=cn+delta;
   if(p>9)return;
   const Y=X.slice();for(const [k,c] of move)Y[k]=c;
   if(p<9) {
    const Z=Array(648).fill(-1);
    P.forEach(({l,p,face,word})=>{
     const a=word[face.reduce((s,{k,d})=>s+d[Y[k]],0)];
     for(let j=0;j<9;j++){const b=a>>(j*2)&3,c=a>>(18+j)&1;for(let z=0;z<3;z++){const e=L[l[j]][p[j][z]],v=+(z===b)^c;if(Z[e]>=0&&Z[e]!==v)throw Error("seam");Z[e]=v;}}
    });
    if(Z.reduce((a,b)=>a+b,0)!==216+p||G.T.some(t=>[0,3].includes(t.reduce((s,x)=>s+Z[x],0))))throw Error("bad witness");
    witness={p,Z:Z.join(""),move,depth};return;
   }
   const k=Y.join('');if(depth===0){const bucket=child[v]??(child[v]=[0,0]);bucket[move.length-1]++;green[k]=(green[k]??0)+1;} push(Y,p,depth+1);
  }
  for(let k=0;k<108&&!witness;k++)for(let c=0;c<6&&!witness;c++)if(c!==X[k]){
   let delta=+(c>=3)-+(X[k]>=3);
   for(const {f,d} of uses[k])delta+=P[f].cost[key[f]+d[c]-d[X[k]]]-old[f];
   single++;accept([[k,c]],delta);
  }
  if(depth===0)for(let k=0;k<108&&!witness;k++)for(let j=k+1;j<108&&!witness;j++){
   const fs=[...new Set(uses[k].concat(uses[j]).map(x=>x.f))];
   for(let a=0;a<6&&!witness;a++)if(a!==X[k])for(let b=0;b<6&&!witness;b++)if(b!==X[j]){
    let delta=+(a>=3)-+(X[k]>=3)+ +(b>=3)-+(X[j]>=3);
    for(const f of fs){
     let z=key[f];for(const u of uses[k])if(u.f===f)z+=u.d[a]-u.d[X[k]];for(const u of uses[j])if(u.f===f)z+=u.d[b]-u.d[X[j]];
     delta+=P[f].cost[z]-old[f];
    }
    double++;accept([[k,a],[j,b]],delta);
   }
  }
  counts[depth]=(counts[depth]??0)+1;
  if(v%1000===0)notify({v,size:Q.length,depth});
 }
 return {size:Q.length,counts,single,double,witness,child,green,Q:Q.map(q=>q.X.join(''))};
}

function stable(G,Q){
 const {A,N,L,EL,EP,V}=G,use=Array(216).fill(0);
 for(const [a,b] of [[1,3],[1,9],[3,27],[10,27]]){
  const M=new Set;for(let x=0;x<81;x++)if(!M.has(x)){
   const P=[];for(const i of [0,a,N[a]])for(const j of [0,b,N[b]])P.push(A[x][A[i][j]]);
   P.forEach(y=>M.add(y));for(const s of [a,b,A[a][b]])for(const z of new Set(P.map(y=>EL[G.edge[y][A[y][s]]])))use[z]++;
  }
 }
 const sh=use.flatMap((u,i)=>u===2?[i]:[]),IX=new Int16Array(216).fill(-1);
 sh.forEach((u,i)=>IX[u]=i);
 const tr=V.map((_,x)=>sh.map(z=>{const q=L[z].map(e=>81*(e/81|0)+A[e%81][x]);return [IX[EL[q[0]]],q.map(e=>EP[e])];}));
 const ts=[{},{}];for(let i=0;i<Q.length;i++){
  const w=Q[i],k=tr.filter(row=>row.every(([v,p],z)=>+w[v]===3*(+w[z]/3|0)+p[+w[z]%3])).length;
  ts[+(i>=216)][k]=(ts[+(i>=216)][k]??0)+1;
 }
 return ts;
}
const G=model(4,[1,3,4,9,10,27,30,37]),H=model(2,[1,3,4]),r=localSearch(G,H,tables(H),run());
const g={};for(const v of Object.values(r.green))g[v]=(g[v]??0)+1;
if(r.witness||r.size!==2808||r.counts[0]!==216||r.counts[1]!==2592||
   r.double!==31201200||r.single!==1516320||g[1]!==2592||
   Object.values(r.child).length!==144||Object.values(r.child).some(([x,y])=>x||y!==18))
 throw Error("shared comparison");
const t=stable(G,r.Q);if(JSON.stringify(t)!=='[{"9":216},{"1":2592}]')throw Error(t);
console.log(t,g);
```
