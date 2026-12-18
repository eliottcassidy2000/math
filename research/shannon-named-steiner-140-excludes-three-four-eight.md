# At 140, the (47,48,45) named-reserve profile is impossible

Use the [named reserve and previous 143 exclusion](./heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md). At 140 progressions there are 15 mixed triangles. If their type counts are cyclic (3,4,8), the progression counts are (47,48,45). **This entire profile is impossible on all three physical clock assignments**. The other three profiles from the [inventory filter](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbedd5f46bcdcee3e6c6e90c920a9380f1090ae/concepts/local-update-global-read/named-31-reserve-140-remaining-inventories.md) remain separate.

## Reusing the middle clock

The middle clock is unchanged compared with (3,4,5): its mixed edges are the three singleton ports of A and the eight majority edges of B, and it must fill with 48 progressions. Thus the prior middle-clock proof yields exactly the same 5,3,0 physical prefixes modulo translation, tested separately by clock assignment. Increasing C from size five to eight cannot add A,B prefixes, since C touches only the external clocks.

For each prefix, cover all middle-clock edges and the fixed mixed edges of A,B. On the residual pairs the only allowed blocks are progression triangles from either external clock and mixed C triangles in the original named orbits. Enumerate exact covers with exactly eight C blocks. Every progression is generated once by extending one named positive edge of its step length; all C candidates come from the given translated reserve. Branch on an uncovered pair with fewest compatible candidates. At each node choose one covering block; distinct options for that pair partition all remaining solutions. The cardinality pruning only removes a C candidate when eight are already selected, or a progression when all remaining block slots are needed for C. No affine or clock symmetry is assumed.

## Result

The respective recursion node counts on the eight prefixes were:

* X first: 163713, 67588, 139590, 119016, 163751.
* Y first: 9453, 14145, 22280.
* Z first: no prefix.

In all **699,536** recursion nodes, there were no completions. This is a branch exclusion, not a new bound below 140. The remaining progression count profiles are cyclic (50,45,45), (48,46,46), and (47,47,46).

## Standalone JavaScript replay

Middle-clock prefix replay adapted from Heraclitus with the exact-cover suffix replacing the five-triangle meet-in-the-middle.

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
  nodes++; if(n===0){if(nC===8)found=chosen.slice();return;}
  let move=null;
  for(let e=0;e<465;e++)if(!covered[e]){
   let cur=[];
   for(const j of lists[e]){const o=options[j];if(o.isC?nC<8:n/3>8-nC)if(o.edges.every(f=>!covered[f]))cur.push(o);}
   if(!cur.length)return;
   if(!move||cur.length<move.length)move=cur;
   if(move.length===1)break;
  }
  for(const o of move){for(const f of o.edges)covered[f]=1;chosen.push(o.p);dfs(n-3,nC+ +o.isC);if(found)return;chosen.pop();for(const f of o.edges)covered[f]=0;}
 }
 dfs(left,0);nodeCounts.push(nodes);
 if(found){const h=[...A,...B].flatMap(o=>TE[o.id]).filter(e=>E[e].c===y);const Q=fill(y,h);const S=found.concat(Q);const test=S.flatMap(([a,b,c])=>[id[a][b],id[a][c],id[b][c]]);if(S.length!==155||new Set(test).size!==465)throw Error("bad");witness={x,S,mixCount:15};break;}
}
stats.push({x,normalized:candidates.length,nodeCounts});
}
return {stats,witness};
}

const check=finish143(namedRepresentatives);
if(JSON.stringify(check)!=="{\"stats\":[{\"x\":0,\"normalized\":5,\"nodeCounts\":[163713,67588,139590,119016,163751]},{\"x\":1,\"normalized\":3,\"nodeCounts\":[9453,14145,22280]},{\"x\":2,\"normalized\":0,\"nodeCounts\":[]}],\"witness\":null}")throw Error("unexpected replay");
console.log(check);
```
