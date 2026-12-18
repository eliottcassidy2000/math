# The named 31-site Steiner reserve has at most 137 progression blocks

The [upper bound 140](./heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md) and [four-profile inventory census](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbedd5f46bcdcee3e6c6e90c920a9380f1090ae/concepts/local-update-global-read/named-31-reserve-140-remaining-inventories.md) reduce 140 to four cyclic profiles. The [saturated case (50,45,45)](./shannon-named-steiner-140-excludes-all-saturated-clocks.md), [(47,48,45)](./shannon-named-steiner-140-excludes-three-four-eight.md), and [(48,46,46)](./shannon-named-steiner-140-excludes-three-seven-five.md) are excluded separately. The last profile **(47,47,46)**, with cyclic mixed counts **(4,5,6)**, is excluded here. Since the progression total is 2 modulo 3, the bound drops to **137**. This is an upper bound, not an attainment result, and applies to the named physical reserve only.

## Final case
Write A=XXY, B=YYZ, C=ZZX. Enumerate A of size four and B of size five by singleton-layer inventories, retaining only inventories with mod-11 total zero. Each singleton set has the same named odd-degree boundary (replace the two majority edges in each mixed triangle by its singleton port over F₂). At the middle clock Y we need the singleton sum of A plus the majority sum of B equal to 11 mod 33. Join by these two exact keys, after normalizing A by translation. No clock relabeling symmetry is used. Reject collisions and apply the unique odd-clock inverse to the 14 middle-clock holes. A binary inverse must give 47 progressions.

The three physical assignments leave **38, 34, 27** prefixes. For each, remove all of Y and all fixed mixed edges. The exact-cover search on the other two clocks allows their progression blocks and the original named C triangles, with a quota of six C blocks. It branches on the uncovered pair with the fewest eligible blocks. The three searches examine **1,729,276, 225,183, 293,360** nodes and find no completion.

The [137 inventory census](./shannon-named-steiner-137-inventory-closure-census.md) gives the distinct cases on the next rung. The upper bound here does not rule out other physical Steiner reserves of higher progression count.

## Standalone replay

The middle-clock inverse derives from Heraclitus's earlier certificate. The signed layer weights, boundary join, and exact-cover suffix are all replayed on named vertices.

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
 const y=(x+1)%3,z=(x+2)%3, cache=new Map(),sx=bank[x],sy=bank[y],candidates=[];
 const R=b=>b.map(o=>E[o.e].i).reduce((n,i)=>n+W[i],0);
 const xBucket=Array.from({length:5},(_,i)=>sx.filter(o=>E[o.e].i===i));
 const yBucket=Array.from({length:5},(_,i)=>sy.filter(o=>E[o.e].i===i));
 function enumerate(k,bucket,fn){
   const I=[];
   function outer(min,total){
      if(I.length===k){
       if(total%11)return;
       const fix=I.map(i=>bucket[i]),arr=[];
       function inner(d,minIndex,xor){
        if(d===k){fn(arr,xor,mod33(total));return;}
        const row=fix[d];for(let a=minIndex;a<row.length;a++){const o=row[a];arr.push(o);inner(d+1,fix[d+1]===row?a+1:0,xor^o.mask);arr.pop();}
       }
       inner(0,0,0);return;
      }
      for(let j=min;j<5;j++){I.push(j);outer(j,total+W[j]);I.pop();}
   }
   outer(0,0);
 }
 enumerate(4,xBucket,(A,mask,m)=>{
  const e=A.map(o=>E[o.e]);if(!e.some(o=>o.s===0))return;
  const repr=s=>e.map(o=>31*o.i+M(o.s-s)).sort((a,b)=>a-b).join(",");
  if(repr(0)!==e.map(o=>repr(o.s)).sort()[0])return;
  const flat=A.flatMap(o=>TE[o.id]);if(new Set(flat).size!==12)return;
  const key=33*mask+mod33(11-m);
  if(!cache.has(key))cache.set(key,[]); cache.get(key).push({A:A.slice(),flat});
 });
 const row=[];
 enumerate(5,yBucket,(B,mask,m)=>{
   const target=mod33(B.reduce((n,o)=>n+o.w,0));
   const arr=cache.get(33*mask+target);if(!arr)return;
   const bf=B.flatMap(o=>TE[o.id]);if(new Set(bf).size!==15)return;
   for(const {A,flat} of arr){
     if(bf.some(e=>flat.includes(e)))continue;
     const yy=flat.concat(bf).filter(e=>E[e].c===y),F=fill(y,yy);
     if(F?.length!==47)continue;candidates.push({A,B:B.slice(),F});
   }
 });
 
 for(const {A,B,F} of candidates){
  const mix=[...A,...B],r=exact(mix.map(o=>TE[o.id]),es[y],[x,z],bank[z],6);
  row.push(r.tally);
  if(r.solution){const S=[...F,...mix.map(o=>T[o.id]),...r.solution];const P=S.flatMap(([a,b,c])=>[id[a][b],id[a][c],id[b][c]]);if(S.length!==155||new Set(P).size!==465)throw Error("bad witness");witness={x,S};break;}
 }
 stats.push(row);  if(witness)break;
}
return {stats,witness};
}

const result=finish143(namedRepresentatives);
const expected=[1729276,225183,293360];
const actual=result.stats.map(row=>row.reduce((a,b)=>a+b,0));
if(result.witness||JSON.stringify(actual)!==JSON.stringify(expected)||JSON.stringify(result.stats.map(row=>row.length))!==JSON.stringify([38,34,27]))throw Error("bad final 140 replay");
console.log(actual);
```
