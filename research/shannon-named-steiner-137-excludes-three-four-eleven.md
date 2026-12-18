# The (46,48,43) named-reserve profile at 137 is excluded

The [137 inventory census](./shannon-named-steiner-137-inventory-closure-census.md) contains mixed counts **(3,4,11)**, giving cyclic progression counts **(46,48,43)**. This profile is impossible. Together with the [saturated exclusion](./shannon-named-steiner-137-saturated-clock-excluded.md), six profiles remain at 137; attaining the bound remains open.

The middle clock touches only the 3 mixed triangles of the preceding type and the 4 of its own type. Changing the third count from eight to eleven preserves precisely the eight physical middle-clock prefixes from the [140 replay](./shannon-named-steiner-140-excludes-three-four-eight.md). The residual exact cover on the other two clocks uses their allowed progression blocks and exactly eleven copies of the third mixed type. All eight branches fail. This is a 1,409,981-node search tree at the new quota, not an inference from the failed smaller quota.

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
const stats=[];let witness=null;
function enumK(B,k,fn){
 const t=[];
 function rec(a,mask,m,w){if(t.length===k){fn(t,mask,mod33(m),mod33(w));return;}
 for(let i=a;i<=B.length-(k-t.length);i++){
  const o=B[i];t.push(o);rec(i+1,mask^o.mask,m+o.m,w+o.w);t.pop();
 }}
 rec(0,0,0,0);
}

const fp=(mask,n)=>(mask*33+n);
for(let x=0;x<3;x++){
 const y=(x+1)%3,z=(x+2)%3; const old=new Map(); let B3=0,B4=0,joint=0,disjoint=0,pass=0;const candidates=[];
 enumK(bank[x],3,(A,mask,m,w)=>{
  if(m%11)return;const e=A.map(o=>o.e);if(new Set(A.flatMap(o=>TE[o.id])).size!==9)return;
  B3++;const k=fp(mask,mod33(11-m));if(!old.has(k))old.set(k,[]);old.get(k).push({A:A.slice(),e,w});
 });
 enumK(bank[y],4,(B,mask,m,w)=>{
  if(m%11)return;B4++;const l=old.get(fp(mask,w));if(!l)return;
  const fixed=B.flatMap(o=>TE[o.id].filter(e=>E[e].c===y));
  if(new Set(fixed).size!==8)return;
  for(const a of l){joint++;
   const h=[...a.e,...fixed];if(new Set(h).size!==11)continue;disjoint++;
   if(fill(y,h)?.length!==48)continue;pass++;
   
   const arr=a.A.map(o=>E[o.e]);
   const repr=s=>arr.map(o=>31*o.i+M(o.s-s)).sort((a,b)=>a-b).map(x=>String(x).padStart(3,"0")).join(",");
   const least=arr.map(o=>repr(o.s)).sort()[0];
   if(repr(0)===least) candidates.push({A:a.A,B:B.slice(),mask});
 
  }
 });
 
const nodeCounts=[]; 
for(const {A,B} of candidates){
 const covered=new Uint8Array(465);const chosen=[...A,...B].map(o=>T[o.id]);let left=0;
 for(const e of [...A,...B].flatMap(o=>TE[o.id]))covered[e]=1;
 for(const e of es[y])covered[e]=1;
 for(let i=0;i<465;i++)if(!covered[i])left++;
 const options=[], lists=E.map(()=>[]);
 const add=(p,isC)=>{const [a,b,c]=p,edges=[id[a][b],id[b][c],id[c][a]];if(edges.some(e=>covered[e]))return;const j=options.length;options.push({p,edges,isC});for(const e of edges)lists[e].push(j);};
 for(const c of [x,z])for(const e of es[c]){const {a,b}=E[e];add([a,b,M(2*b-a)],false);}
 for(const obj of bank[z])add(T[obj.id],true);
 let nodes=0,found=null;
 function dfs(n,nC){
  nodes++; if(n===0){if(nC===11)found=chosen.slice();return;}
  let move=null;
  for(let e=0;e<465;e++)if(!covered[e]){
   let cur=[];
   for(const j of lists[e]){const o=options[j];if(o.isC?nC<11:n/3>11-nC)if(o.edges.every(f=>!covered[f]))cur.push(o);}
   if(!cur.length)return;
   if(!move||cur.length<move.length)move=cur;
   if(move.length===1)break;
  }
  for(const o of move){for(const f of o.edges)covered[f]=1;chosen.push(o.p);dfs(n-3,nC+ +o.isC);if(found)return;chosen.pop();for(const f of o.edges)covered[f]=0;}
 }
 dfs(left,0);nodeCounts.push(nodes);
 if(found){const h=[...A,...B].flatMap(o=>TE[o.id]).filter(e=>E[e].c===y);const Q=fill(y,h);const S=found.concat(Q);const test=S.flatMap(([a,b,c])=>[id[a][b],id[a][c],id[b][c]]);if(S.length!==155||new Set(test).size!==465)throw Error("bad");witness={x,S,mixCount:18};break;}
}
stats.push({x,normalized:candidates.length,nodeCounts});
}
return {stats,witness};
}

const result=finish143(namedRepresentatives);
if(JSON.stringify(result)!=="{\"stats\":[{\"x\":0,\"normalized\":5,\"nodeCounts\":[333743,136138,268204,263168,347072]},{\"x\":1,\"normalized\":3,\"nodeCounts\":[11913,17521,32222]},{\"x\":2,\"normalized\":0,\"nodeCounts\":[]}],\"witness\":null}")throw Error("unexpected 3,4,11 replay");
console.log(result);
```
