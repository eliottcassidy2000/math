# Fourth exterior shell and all degree-two exits of the 225-edge plateau

Take the [nine-octagon frozen family](./euler_erdos151_eight_state_blocks_physical_polynomial_and_boundary_20261212.md) on the 81-site board. Form a multigraph whose vertices are the nine four-plane blocks and whose edges are the 72 exterior registers. The multigraph is exactly **2K9**: two parallel registers between every pair. It is distinct from the actual 81-site graph and from the Cartesian product of internal octagons.

**Fourth shell.** Reopen exactly four exterior registers, each changing its marked symbol, and reoptimize all internal and private lines. The minimum is **227**, achieved by exactly **4,176 exterior assignments**. Of these, 3,744 have connected support and 432 are disjoint pairs of optimum two-edge repairs. The unrestricted board minimum is not established here.

**All degree-two exits.** If the changed exterior support has maximum block degree at most two and is nonempty, its optimum is never below 225. Exactly **nine** assignments attain 225, all changing eight light registers around a simple octagon. Each omits a different one of the nine blocks. These nine exterior assignments are outside the frozen family and each has eight physical 225-edge completions, all aperiodic: **72 new physical optima** in this degree-two class.

## The exterior degree-two mechanism

At a block, let g be the minimum local excess on its internal shared and private lines with its current exterior symbols. Then the change from 225 is

    δ = (# doubled exterior changes) + Σ_affected blocks (g−1).

A one-change block has g≥1 (g≥2 when the changed register stays light). An exactly-two-change block can have g=0 only if both registers double and their other blocks are the two different neighbors on one affine line through the block. The nine block labels here are F3²: indices i use coordinates (i mod 3, floor(i/3)). Both statements come from one block's exact local four-plane table and translation.

On a path or a cycle through at least four blocks, two zero-cost blocks cannot be adjacent: that would put four distinct blocks on a three-point line. So the zero-cost blocks use two doubled registers apiece, without sharing them. Doubling any exterior line there gives strictly positive δ. A two-register parallel cycle cannot have a zero-cost block, and the [third-shell theorem](https://github.com/eliottcassidy2000/math/commit/30baa19febcccfbbccd14be71241dc3bf26e2668) already covers triangles. Therefore a nonempty connected degree-two support can tie 225 only if **all changed registers stay light**, it has no endpoint, and each local turn has g=1.

For every exterior register exactly one of its two alternative light symbols can participate in a g=1 turn at both endpoints. After discarding the other symbol, there is precisely one allowed turn at each end of every surviving register. Those 72 active registers decompose into nine octagons, each through eight distinct blocks. This proves completeness, not just existence. The group of nine translations is transitive on the octagons because it acts regularly on the omitted block. For the witness in original shared-line indexing
```
    (1,1),(57,2),(94,0),(49,0),(23,1),(80,1),(89,1),(29,2)
```
the eight touched blocks have one optimum physical completion each; the ninth retains its eight choices. The full physical polynomial for each touched block starts z+36z²+568z³ (same complete polynomial in all eight blocks), compared with 8z+240z²+3224z³ in the untouched block. Directly translating the eight resulting physical palettes against all 81 translations detects only the identity; this check transports actual edges. Translation then gives 72 aperiodic minima outside the original boundary.

## The fourth shell count and the affine pair repair

The connected four-edge supports of 2K9 number 307,692:
- With three vertices: 15 choices on each triple, from multiplicities (2,2,0) or (2,1,1).
- With four vertices: 432 choices on each quadruple, either choosing four distinct pairs or a tree with one doubled pair.
- With five vertices: 2,000 choices on each quintuple, by the 125 marked trees and 16 choices of parallel lanes.

No nonidentity translation of order three fixes a four-register support. Quotient by the nine translations and check 34,188 supports, with 5^4 assignments each. The 416 minimizing representatives give 3,744 connected assignments. Their sorted degree profiles (before multiplying by nine) have counts 16, 80, 120, 40, 160 for (2,3,3), (1,2,2,3), (1,1,1,2,3), (2,2,2,2), (1,1,2,2,2) respectively.

On two changed exterior lines, exactly 72 assignments attain 226. Their touched triples are exactly the 12 affine lines of F3², with six states per line. Each two-line optimum doubles both changed registers; both ends cost one locally, and together the central block costs zero. Disconnected fourth-shell optima can only join two disjoint copies of this repair. Thus there are four directions, three unordered pairs of parallel affine lines per direction, and 6² assignments per pair, giving 432.

## Reproducible core

The four-plane minimum is a min-plus transfer around a 4-cycle of internal registers. The replay forms one six-by-six local matrix at each plane, including the one charged internal double, and contracts opposite half-cycles exactly. This allows the full fourth shell to be checked using 21,367,500 translated assignments. This core reproduces the local zero test, nine external octagons, and connected shell counts. For full private multiplicities, use the same tables with the private-doubling multiplicities (rather than just their minima), as in the previous nine-block enumerator.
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
  const cost=new Int8Array(size).fill(127),word=new Int32Array(size).fill(-1),counts=Array.from({length:4},()=>new Uint16Array(size));
  for(let b=0;b<512;b++){
   let c=0;for(let j=0;j<9;j++)if(b>>j&1&&!(mask>>j&1))c++;
   for(const r of TAB[b]){
    let k=0,s=0;
    for(let j=0;j<9;j++)if(mask>>j&1)k+=pow[s++]*((r>>(2*j)&3)+3*(b>>j&1));
    counts[c][k]++;if(c<cost[k]){cost[k]=c;word[k]=r|(b<<18);}
   }
  }
  tables.set(mask,{cost,word,counts});return{cost,word,counts};
 }
 const uses=shared.map(x=>[]),P=P0.map(({l,p},f)=>{
  const face=[],mp=0;let mask=0;
  for(let j=0;j<9;j++)if(I[l[j]]>=0){
   let b=pow[face.length],k=I[l[j]],d=Array.from({length:6},(_,z)=>b*(p[j].indexOf(z%3)+3*(z/3|0)));
   face.push({k,j,d});uses[k].push({f,d});mask|=1<<j;
  }
  return {l,p,face,...table(mask)};
 });

return {P,shared,uses};}
const G=model(4,[1,3,4,9,10,27,30,37]),H=model(2,[1,3,4]),{P,shared,uses}=localSearch(G,H,tables(H));
const X=[..."020221011221011020011020221411225030225030411030411225202001211112022010100121220202100112121022001010211220"].map(Number),B=[[[0,27,54,81],[0,9,18,27]],[[4,32,58,95],[1,10,23,31]],[[8,34,62,106],[2,11,25,35]],[[10,38,68,86],[3,13,20,32]],[[14,40,69,97],[4,14,22,33]],[[15,42,64,99],[5,12,24,28]],[[20,46,79,88],[6,17,19,34]],[[21,48,74,90],[7,15,21,29]],[[25,53,75,104],[8,16,26,30]]];


const fB=new Map(B.flatMap(([L,F],i)=>F.map(f=>[f,i]))),edge=shared.map((_,k)=>[...new Set(uses[k].map(u=>fB.get(u.f)))]);
const free=edge.flatMap((a,k)=>a.length===2?[k]:[]),fid=new Map(free.map((x,j)=>[x,j])),I=new Map(shared.map((x,j)=>[x,j]));
const geo=Array.from({length:9},()=>Array(9).fill(0));for(const k of free){const [i,j]=edge[k];geo[i][j]++;geo[j][i]++;}
if(geo.some((a,i)=>a.some((x,j)=>x!==(i===j?0:2))))throw Error("not double K9");
const H0=[0,14,25,32,43,45,61,63,77];
const trans=H0.map(t=>shared.map(u=>{const ed=G.L[u].map(e=>81*(e/81|0)+G.A[e%81][t]);return [I.get(G.EL[ed[0]]),ed.map(e=>G.EP[e])];}));
const Mp=trans.map(row=>free.map(k=>fid.get(row[k][0]))),Back=Array(9);
for(const tr of trans){
 const imageBlock=edge[tr[B[0][0][0]][0]][0];Back[imageBlock]=Array(108);
 tr.forEach(([k,pi],j)=>{Back[imageBlock][k]=[j,[0,1,2].map(x=>pi.indexOf(x))];});
}
if(Back.some(x=>!x)||Back.filter(Boolean).length!==9)throw Error("not regular");
const F0=B[0][1],L0=B[0][0], F=[F0[0]];
while(F.length<4){
 const f=F.at(-1), next=F0.find(g=>!F.includes(g)&&L0.some(k=>uses[k].some(u=>u.f===f)&&uses[k].some(u=>u.f===g)));
 if(next===undefined)throw Error("no cycle");F.push(next);
}
const J=F.map((f,i)=>L0.find(k=>uses[k].some(u=>u.f===f)&&uses[k].some(u=>u.f===F[(i+1)%4])));
if(new Set(J).size!==4)throw Error("cycle failed");
const P6=[1,6,36,216],D=1296,W=[1,D,D*D,D**3],pos=new Map(),A=[];
for(let i=0;i<4;i++){
 const K=P[F[i]],in0=K.face.find(x=>x.k===J[(i+3)%4]),in1=K.face.find(x=>x.k===J[i]);
 const E=K.face.filter(q=>free.includes(q.k));if(E.length!==4)throw Error("ports");
 E.forEach(({k},j)=>pos.set(k,[i,j]));let a=new Uint8Array(D*36);
 for(let s=0;s<D;s++){
  const off=E.reduce((a,{d},j)=>a+d[Math.floor(s/P6[j])%6],0);
  for(let u=0;u<6;u++)for(let v=0;v<6;v++)a[s*36+u*6+v]=Math.min(127,K.cost[off+in0.d[u]+in1.d[v]]+ +(v>=3));
 }
 A.push(a);
}
const start=[...pos.entries()].reduce((s,[k,[i,j]])=>s+W[i]*P6[j]*X[k],0);
const E=free.map(k=>({k,b:edge[k],mask:edge[k].reduce((s,i)=>s|1<<i,0),d:Array.from({length:6},(_,x)=>x).filter(x=>x!==X[k]).map(c=>{
 const a=edge[k].map(i=>{const [k0,Binv]=Back[i][k],[f,j]=pos.get(k0),v=Binv[c%3]+3*(c/3|0);return (v-X[k0])*W[f]*P6[j];});return {c,a,db:+(c>=3)};
})}));
const M=[new Map(),new Map()], cache=new Map();let misses=0;
function pair(i,key){
 let x=M[i].get(key);if(x)return x;
 const b0=(key%D)*36,b1=Math.floor(key/D)*36;
 const L=A[2*i],R=A[2*i+1];
 x=new Uint8Array(36).fill(127);
 for(let u=0;u<6;u++)for(let v=0;v<6;v++){const m=L[b0+u*6+v];if(m===127)continue;for(let w=0;w<6;w++){const q=m+R[b1+v*6+w],j=u*6+w;if(q<x[j])x[j]=q;}}
 M[i].set(key,x);return x;
}
function val(code){
 let c=cache.get(code);if(c!==undefined)return c;
 const a=pair(0,code%(D*D)),b=pair(1,Math.floor(code/(D*D)));c=127;
 for(let u=0;u<6;u++)for(let v=0;v<6;v++)c=Math.min(c,a[u*6+v]+b[v*6+u]);
 cache.set(code,c);misses++;return c;
}
if(val(start)!==1)throw Error("baseline");
const S=[], codes=Array(9).fill(start),pop=Array.from({length:512},(_,x)=>x.toString(2).replaceAll('0','').length);
const result={}; 
function run(h){
 let supports=0, reps=0,assignments=0,lo=127,how=0,ex,shapes={};const Y=[];
 function evalSupport(mask){
   // Every supported edge is in one connected component of the block multigraph.
   let x=E[S[0]].mask;
   for(let j=1;j<h;j++)for(const i of S)if(x&E[i].mask)x|=E[i].mask;
   if(x!==mask)return;
   supports++;
   const key=S.reduce((s,i)=>s*72+i,0);
   for(let t=1;t<Mp.length;t++)if(S.map(i=>Mp[t][i]).sort((a,b)=>a-b).reduce((s,i)=>s*72+i,0)<key)return;
   reps++;
   const T=Array.from({length:9},(_,i)=>i).filter(i=>mask>>i&1),base=9-T.length;
   function go(p,c){
    if(p===h){
     let q=c+base;for(const j of T)q+=val(codes[j]);assignments++;
     if(q<lo){lo=q;how=0;ex=Y.map((v,i)=>[E[S[i]].k,v]);shapes={};}
     if(q===lo){how++;const shape=T.map(j=>S.filter(i=>E[i].mask>>j&1).length).sort().join();shapes[shape]=(shapes[shape]??0)+1;}return;
    }
    const {b:[u,v],d}=E[S[p]];for(const {c:x,a,db} of d){codes[u]+=a[0];codes[v]+=a[1];Y[p]=x;go(p+1,c+db);codes[u]-=a[0];codes[v]-=a[1];}
   }
   go(0,0);
   
 }
 function pick(i,mask){if(S.length===h){evalSupport(mask);return;}for(let j=i;j<=72-(h-S.length);j++){S.push(j);pick(j+1,mask|E[j].mask);S.pop();}}
 pick(0,0);return {h,supports,reps,assignments,lo,how,ex,shapes,misses,pairs:M.map(x=>x.size)};
}


const L=E.filter(e=>e.b.includes(0));const Va=(z,a)=>a.a[z.b.indexOf(0)];
for(const z of L)for(const a of z.d)if(val(start+Va(z,a))<(a.db?1:2))throw Error("endpoint");
let z0=0;
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const z=L[i],w=L[j],u=z.b.find(x=>x!==0),v=w.b.find(x=>x!==0);
 const col=u!==v&&((u%3+v%3)%3===0&&((u/3|0)+(v/3|0))%3===0);
 for(const a of z.d)for(const b of w.d)if(val(start+Va(z,a)+Va(w,b))===0){
  z0++;if(!col||a.db+b.db!==2)throw Error("zero turn");
 }
}
if(z0!==8)throw Error("zero turns");


const T=new Map(),edx=E.flatMap((z,i)=>z.d.filter(a=>a.db===0).map(a=>({...a,b:z.b,p:i}))),U=edx.map((_,i)=>i);
const nbs=Array.from({length:9},(_,x)=>U.filter(j=>edx[j].b.includes(x)));
const key=(x,i)=>x*144+i,delta=(x,i)=>edx[i].a[edx[i].b.indexOf(x)],other=(x,i)=>edx[i].b.find(y=>y!==x);
for(let x=0;x<9;x++)for(let i of nbs[x])T.set(key(x,i),nbs[x].filter(j=>edx[i].p!==edx[j].p&&val(start+delta(x,i)+delta(x,j))===1));

const alive=new Set(U.filter(i=>edx[i].b.every(x=>T.get(key(x,i)).length)));
if(alive.size!==72||E.some((_,p)=>[...alive].filter(i=>edx[i].p===p).length!==1))throw Error("active states");
for(const i of alive)for(const x of edx[i].b)
 if(T.get(key(x,i)).filter(j=>alive.has(j)).length!==1)throw Error("not unique turn");
const seen=new Set(),omitted=[];
for(const i of alive)if(!seen.has(i)){
 let q=[i];seen.add(i);
 for(let j=0;j<q.length;j++)for(const x of edx[q[j]].b)for(const u of T.get(key(x,q[j])))if(alive.has(u)&&!seen.has(u)){seen.add(u);q.push(u);}
 const VS=new Set(q.flatMap(j=>edx[j].b));
 if(q.length!==8||VS.size!==8)throw Error("not octagon");
 omitted.push(Array.from({length:9},(_,x)=>x).find(x=>!VS.has(x)));
}
if(new Set(omitted).size!==9)throw Error("missing octagon");
const chk=run(2),m=run(4);
if(chk.lo!==10||chk.how!==8||m.supports!==307692||m.reps!==34188||m.assignments!==21367500||m.lo!==11||m.how!==416)throw Error("shell");

```
