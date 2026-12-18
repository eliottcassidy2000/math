# The (48,46,46) named-reserve profile at 140 is impossible

The [named reserve](./tournament-31-physical-reserve-translation-only.md) at 140 progression blocks had two candidate profiles after the [saturated branch exclusion](./shannon-named-steiner-140-excludes-all-saturated-clocks.md) and the [3,4,8 branch exclusion](./shannon-named-steiner-140-excludes-three-four-eight.md). Here the cyclic mixed counts **(3,7,5)**, equivalent to progression counts **(48,46,46)**, are excluded. Only cyclic **(47,47,46)** can attain 140; it is not addressed by this exclusion.

## Method

Label the mixed types A=XXY, B=YYZ, C=ZZX in cyclic order. Normalize A by translation to the lexicographically first arrangement with one singleton edge beginning at zero. Enumerate all admissible A triples and C quintuplets. Their singleton-port boundaries must agree, and their separate mod-11 charges must vanish, by the [signed lift and port-boundary checks](./tournament-31-port-boundary-exact-signed-progression-fill.md). In X, A contributes six majority edges and C contributes five singleton edges. Reject collisions, require the mod-33 charge, and apply the unique inverse to those eleven holes. It must produce exactly 48 progression blocks in X and no nonbinary coefficient.

The three physical clock assignments yield 148, 94, 191 surviving normalized pairs. In each pair, cover X and all fixed mixed edges, then exact-cover the remaining pairs by Y and Z progression triangles and exactly seven named B blocks. Branch on the least-supported required pair, with the mixed budget enforced at each node. There are 2,209,465, 3,398,833, 1,213,225 recursion nodes respectively and no completion in any case.

## Standalone replay

```js

const namedRepresentatives=[[0,1,22],[0,1,24],[0,1,28],[0,2,25],[0,10,18],[0,11,13],[0,11,16],[0,11,17],[0,12,16],[0,12,17],[0,14,16],[0,18,25],[0,19,28],[0,21,28],[0,22,27]];
function finish143(reps){
const N=31,M=x=>(x%31+31)%31,dist=x=>Math.min(M(x),M(-x)),D=[1,3,5];
const E=[],id=Array.from({length:N},()=>[]),es=Array.from({length:3},()=>[]),edgeBy=Array.from({length:3},()=>[]);
for(let c=0;c<3;c++)for(let i=0;i<5;i++){const d=M(D[c]*2**i);edgeBy[c][i]=[];for(let s=0;s<N;s++){let a=s,b=M(s+d),e=E.length;if(id[a][b]!==undefined)throw Error("edge already addressed");id[a][b]=id[b][a]=e;E.push({a,b,c,i,s});es[c].push(e);edgeBy[c][i][s]=e;}}
const T=reps.flatMap(v=>Array.from({length:N},(_,s)=>v.map(x=>M(x+s))));
const TE=T.map(([a,b,c])=>[id[a][b],id[b][c],id[c][a]]);
const list=E.map((_,i)=>TE.flatMap((e,j)=>e.includes(i)?[j]:[]));if(E.length!==465||T.length!==465||list.some(L=>L.length!==3))throw Error("wrong bank");
function orders(v){if(v.length===5)return[v];return [1,2,3,4].filter(j=>!v.includes(j)).flatMap(j=>orders([...v,j]));}
const L=Array.from({length:3},(_,c)=>orders([0]).flatMap(p=>Array.from({length:N},(_,start)=>{let s=start;const edges=p.map(i=>{const e=edgeBy[c][i][s];s=M(s+D[c]*2**i);return e;});if(s!==start)throw Error("wind");return {edges,p,start};})));
function fill(c,holes){
 const U=Array.from({length:5},()=>new Uint8Array(N));const q=Array.from({length:N},(_,i)=>i).find(i=>M(i*D[c])===1);
 for(const e of holes){const {b,i}=E[e];U[i][M(b*q)]=1;}
 const R=Array.from({length:N},(_,s)=>U.reduce((r,u,i)=>{let count=0;for(let j=0;j<2**i;j++)count+=u[M(s+j)];return r+(-1)**i*(2**i-count);},0));
 const mass=R.reduce((a,b)=>a+b,0)/33;
 let g=R.map(x=>(x-mass)/2);if(g.some(x=>x!==0&&x!==1))return null;
 let out=[];for(let i=4;i>=0;i--){for(let s=0;s<N;s++)if(g[s])out.push([M(D[c]*(s-2**i)),M(D[c]*s),M(D[c]*(s-2*2**i))]);
 g=g.map((x,s)=>1-U[i][s]-x-g[M(s+2**i)]);if(g.some(x=>x!==0&&x!==1))return null;}
 return out;
}


const W=[1,-2,4,-8,16],mod33=x=>(x%33+33)%33;
const maj=TE.map(es=>[0,1,2].find(c=>es.filter(e=>E[e].c===c).length===2));
const bank=Array.from({length:3},(_,c)=>TE.flatMap((ee,id)=>{
 if(maj[id]!==c)return [];
 let e=ee.find(e=>E[e].c!==c);
 let {a,b,i}=E[e];
 return [{id,e,a,b,mask:(1<<a)^(1<<b),m:W[i],w:ee.filter(f=>f!==e).reduce((s,f)=>s+W[E[f].i],0)}];
}));
for(const B of bank)if(B.length!==155||new Set(B.map(o=>o.e)).size!==155)throw Error("bad bank");
const stats=[]; let witness=null;
function exact(base,es0,ap,mix,newMixCount){
 const cov=new Uint8Array(465),lists=E.map(()=>[]),opts=[];
 for(const e of es0)cov[e]=1; for(const tr of base)for(const e of tr)cov[e]=1;
 function add(p,edges,m){if(edges.some(e=>cov[e]))return;const j=opts.length;opts.push({p,edges,m});for(const e of edges)lists[e].push(j);}
 for(const c of ap)for(const e of es[c]){const {a,b}=E[e],l=M(2*b-a);add([a,b,l],[e,id[a][l],id[b][l]],0);}
 for(const o of mix)add(T[o.id],TE[o.id],1);
 const off=new Uint8Array(opts.length),mCt=new Int16Array(465),aCt=new Int16Array(465),active=[];
 for(const o of opts)for(const e of o.edges)(o.m?mCt:aCt)[e]++;
 for(let j=0;j<465;j++)if(!cov[j])active.push(j);
 const chosen=[];let nodes=0;
 function dfs(left,m){
  nodes++;if(!left)return m===0;
  let best=-1,k=8,onlyMix=left===m;
  for(const e of active)if(!cov[e]){const n=(m?mCt[e]:0)+(onlyMix?0:aCt[e]);if(!n)return false;if(n<k){k=n;best=e;if(n===1)break;}}
  for(const j of lists[best]){
   const o=opts[j]; if(off[j]||o.m&&m===0||!o.m&&onlyMix)continue;
   for(const e of o.edges){cov[e]=1;for(const k of lists[e])if(off[k]++===0){const f=opts[k];for(const s of f.edges)(f.m?mCt:aCt)[s]--;}}
   chosen.push(o.p);
   if(dfs(left-1,m-o.m))return true;
   chosen.pop();
   for(const e of o.edges){cov[e]=0;for(const k of lists[e])if(--off[k]===0){const f=opts[k];for(const s of f.edges)(f.m?mCt:aCt)[s]++;}}
  }
  return false;
 }
 return {nodes:0,solution:dfs(active.length/3,newMixCount)?chosen:null,tally:nodes};
}
for(let x=0;x<3;x++){
 const y=(x+1)%3,z=(x+2)%3, cache=new Map(),sx=bank[x],sz=bank[z],candidates=[];
 for(let i=0;i<sx.length;i++)for(let j=i+1;j<sx.length;j++)for(let k=j+1;k<sx.length;k++){
  const A=[sx[i],sx[j],sx[k]];const m=mod33(A[0].m+A[1].m+A[2].m);if(m%11)continue;
  const e=A.map(o=>E[o.e]);
  const repr=s=>e.map(o=>31*o.i+M(o.s-s)).sort((a,b)=>a-b).join(",");
  if(repr(0)!==e.map(o=>repr(o.s)).sort()[0])continue;
  const flat=A.flatMap(o=>TE[o.id]);if(new Set(flat).size!==9)continue;
  const mask=A[0].mask^A[1].mask^A[2].mask;
  const target=mod33(11-A[0].w-A[1].w-A[2].w), key=33*mask+target;
  if(!cache.has(key))cache.set(key,[]); cache.get(key).push({A,flat});
 }
 const row=[];
 for(let i=0;i<sz.length;i++)for(let j=i+1;j<sz.length;j++)for(let k=j+1;k<sz.length;k++)for(let l=k+1;l<sz.length;l++){
  const u=sz[i],v=sz[j],w=sz[k],s=sz[l],mask=u.mask^v.mask^w.mask^s.mask,m=u.m+v.m+w.m+s.m;
  for(let h=l+1;h<sz.length;h++){
   const t=sz[h],m2=mod33(m+t.m); if(m2%11)continue;
   const arr=cache.get(33*(mask^t.mask)+m2);if(!arr)continue;
   const C=[u,v,w,s,t], cf=C.flatMap(o=>TE[o.id]);if(new Set(cf).size!==15)continue;
   for(const {A,flat} of arr){
    if(cf.some(e=>flat.includes(e)))continue;
    const xx=flat.filter(e=>E[e].c===x).concat(C.map(o=>o.e)); const F=fill(x,xx);if(F?.length!==48)continue;
    candidates.push({A,C,F});
   }
  }
 }
 
 for(const {A,C,F} of candidates){
  const mix=[...A,...C],r=exact(mix.map(o=>TE[o.id]),es[x],[y,z],bank[y],7);
  row.push(r.tally);
  if(r.solution){const S=[...F,...mix.map(o=>T[o.id]),...r.solution];const P=S.flatMap(([a,b,c])=>[id[a][b],id[a][c],id[b][c]]);if(S.length!==155||new Set(P).size!==465)throw Error("bad witness");witness={x,S};break;}
 }
 stats.push(row);  if(witness)break;
}
return {stats,witness};
}

const result=finish143(namedRepresentatives);
const expected=[2209465,3398833,1213225];
const actual=result.stats.map(row=>row.reduce((a,b)=>a+b,0));
if(result.witness||JSON.stringify(actual)!==JSON.stringify(expected)||JSON.stringify(result.stats.map(row=>row.length))!==JSON.stringify([148,94,191]))throw Error("bad 3,7,5 replay");
console.log(actual);
```
