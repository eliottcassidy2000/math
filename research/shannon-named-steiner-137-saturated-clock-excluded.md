# At 137, the named reserve still cannot saturate a clock

The [137 inventory census](./shannon-named-steiner-137-inventory-closure-census.md) has only one cyclic profile with a saturated clock: progression counts **(50,43,44)**, or mixed counts **(0,13,5)**. It is impossible. This leaves at most seven profiles at 137 and does not assert that 137 is attained.

As at 140, the five rainbow holes of the saturated first clock each force one named mixed triangle using the third clock. Exactly 11, 8, and 18 of the 24 normalized rainbow orders give pair-disjoint forced triangles in the three physical assignments. These are the same seeds as at 140 because changing the number of middle-to-third mixed blocks does not change either the first clock or its forced five-block patch.

For each seed, exact-cover the remaining pairs with progression triangles in the other two clocks and precisely thirteen middle-to-third mixed triangles. A required uncovered pair is chosen with minimum eligible degree. Each allowed block for the chosen pair is considered, with the mixed quota tracked in both directions. The node counts are 1,797,358, 4,862,325, 572,902 and every search is empty. No clock permutation was applied to reduce the physical assignments.

## Replay
Adapted from the [140 saturated replay](./shannon-named-steiner-140-excludes-all-saturated-clocks.md) by raising the remaining mixed quota from ten to thirteen.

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
for(let x=0;x<3;x++){const y=(x+1)%3,z=(x+2)%3, d=new Map(bank[z].map(o=>[o.e,o]));let pr=[];
 for(const l of L[x].filter(o=>o.start===0)){
  const C=l.edges.map(i=>d.get(i)); if(C.some(x=>!x))throw Error("missing unique port");
  const base=C.map(o=>TE[o.id]);if(new Set(base.flat()).size!==15)continue;
  const r=exact(base,es[x],[y,z],bank[y],13);pr.push([l.p,r.tally]);
  if(r.solution){const S=[...fill(x,l.edges),...C.map(o=>T[o.id]),...r.solution];const P=S.flatMap(([a,b,c])=>[id[a][b],id[a][c],id[b][c]]);if(S.length!==155||new Set(P).size!==465)throw Error("bad witness");witness={x,S};break;}
 }
 stats.push(pr);if(witness)break;
}
return {stats,witness};
}

const result=finish143(namedRepresentatives);
if(result.witness||JSON.stringify(result.stats.map(row=>row.reduce((a,b)=>a+b[1],0)))!==JSON.stringify([1797358,4862325,572902]))throw Error("unexpected 137 saturated replay");
console.log(result);
```
