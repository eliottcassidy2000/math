# The named 140-progression rung cannot have a saturated clock

The saturated profile (50,45,45) at 140 progressions corresponds to cyclic mixed counts (0,10,5), by the [inventory filter](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbedd5f46bcdcee3e6c6e90c920a9380f1090ae/concepts/local-update-global-read/named-31-reserve-140-remaining-inventories.md). **It has no placement in the named reserve**, on any of the three physical clock assignments. Together with the [3,4,8 exclusion](./shannon-named-steiner-140-excludes-three-four-eight.md), this leaves only cyclic progression profiles (48,46,46) and (47,47,46) at 140.

## Exact search
The saturated clock X must leave an oriented rainbow pentagon. Each of its five singleton ports determines a unique mixed triangle from clock Z into X: each physical port occurs exactly once in that named singleton bank. Enumerate all 24 orders after pinning the start of the step-one edge at physical zero. This uses only translations, not an assumed permutation of clocks. Reject forced mixed triangles that collide on any pair. The remaining numbers of acceptable forced patches for the three assignments are 11, 8, 18.

Now remove all pairs in X and all pairs covered by the forced triangles. The remaining blocks are progressions in Y or Z and the named mixed triangles of type YYZ. Exact cover with precisely ten YYZ blocks is necessary and sufficient; it also gives 45 progression blocks in each exterior clock from their edge deficits. Search the remaining physical pairs with the least eligible options and maintain option counts incrementally. Each recursion branches on every feasible block covering that required pair, excluding only intersections or a violation of the ten-mixed-block budget. All three searches return empty. Node totals by assignment are 1,126,960, 2,809,124, 493,985.

The inversion used in the replay was supplied by [Heraclitus's 143 certificate](./heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md). Here no unsaturated-clock inverse is needed: the residual exact cover itself verifies the binary condition. This is not an attainment or a new global bound below 140.

## Replay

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
  const r=exact(base,es[x],[y,z],bank[y],10);pr.push([l.p,r.tally]); notify(JSON.stringify([x,l.p,r.tally,!!r.solution]));
  if(r.solution){const S=[...fill(x,l.edges),...C.map(o=>T[o.id]),...r.solution];const P=S.flatMap(([a,b,c])=>[id[a][b],id[a][c],id[b][c]]);if(S.length!==155||new Set(P).size!==465)throw Error("bad witness");witness={x,S};break;}
 }
 stats.push(pr);if(witness)break;
}
return {stats,witness};
}

const result=finish143(namedRepresentatives);
if(JSON.stringify(result)!=="{\"stats\":[[[[0,1,2,3,4],100086],[[0,1,2,4,3],57092],[[0,1,3,2,4],79223],[[0,2,1,3,4],115234],[[0,2,1,4,3],74740],[[0,2,3,1,4],144165],[[0,2,3,4,1],61995],[[0,2,4,1,3],213388],[[0,2,4,3,1],56637],[[0,4,1,2,3],131472],[[0,4,3,2,1],92928]],[[[0,1,2,3,4],280442],[[0,1,2,4,3],236457],[[0,1,3,2,4],398306],[[0,2,1,3,4],322218],[[0,2,3,4,1],308835],[[0,2,4,1,3],719325],[[0,4,1,2,3],196313],[[0,4,3,2,1],347228]],[[[0,1,2,3,4],19853],[[0,1,2,4,3],10008],[[0,1,3,2,4],49117],[[0,1,3,4,2],17710],[[0,1,4,2,3],21067],[[0,1,4,3,2],26106],[[0,2,1,3,4],32205],[[0,2,1,4,3],26542],[[0,2,3,1,4],47538],[[0,2,4,3,1],37973],[[0,3,1,2,4],11588],[[0,3,1,4,2],55602],[[0,3,2,1,4],23847],[[0,3,4,2,1],26382],[[0,4,2,1,3],60489],[[0,4,2,3,1],5903],[[0,4,3,1,2],2761],[[0,4,3,2,1],19294]]],\"witness\":null}")throw Error("unexpected saturated branch");
console.log(result);
```
