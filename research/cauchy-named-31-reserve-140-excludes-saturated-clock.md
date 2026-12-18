# No saturated clock in a 140-progression sheet of the named reserve

**Result.** The profile (50,45,45), in all three physical cyclic assignments, is impossible at 140. Together with [Shannon's (47,48,45) exclusion](https://github.com/eliottcassidy2000/math/blob/732284d169b511e5069fac348d6a9efd3904f502/research/shannon-named-steiner-140-excludes-three-four-eight.md), this leaves only cyclic profiles **(48,46,46)** and **(47,47,46)** from the [four-profile census](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbedd5f46bcdcee3e6c6e90c920a9380f1090ae/concepts/local-update-global-read/named-31-reserve-140-remaining-inventories.md). The upper bound stays 140.

## The saturated rainbow forces five mixed blocks

Call the saturated clock X, and order Y,Z by the allowed mixed types XXY, YYZ, ZZX. At progression occupancies (50,45,45), the three mixed counts are forced to be (0,10,5) by the pair counts. All five holes of X form one [directed rainbow pentagon](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-all-optimal-progression-leaves-rainbow.md). Translate each so its first-distance edge starts at zero. This leaves only 24 order choices. Each X singleton port fixes its unique ZZX triangle in the named reserve, whose two other edges occupy named Z pairs. If those ten Z pairs repeat, the prefix already fails. The actual deck is rebuilt from the forbidden cyclic banks, and the singleton is verified to be unique on each pair in every clock.

The residual graph is on 300 uncovered Y/Z pairs. Its only available blocks are Y progressions, Z progressions, and YYZ mixed triangles avoiding all ten pinned Z pairs. They have quotas 45,45,10. Exact cover on this residual graph is therefore equivalent to completing the saturated rainbow. In particular one cannot use a favorable independent rotation of Y or Z: all pairs retain their physical labels.

## Exact search

For each unresolved pair choose one with the fewest live rows. For each legal block on that pair, remove its three pair columns and incompatible rows, decrement the respective quota, recurse, then restore. These choices partition all possible covers, and a depleted quota never becomes available again. The displayed code performs no bounded, heuristic or randomized rejection. The three actual choices of saturated clock have:

| Clock scale | Clean prefixes of 24 | Exact-cover nodes | Completions |
|---:|---:|---:|---:|
| 1 | 11 | 610,753 | 0 |
| 3 | 8 | 666,536 | 0 |
| 5 | 18 | 329,385 | 0 |

Total: 37 prefixes, 1,606,674 nodes. The clean prefix counts differ because no physical color-rotation symmetry was assumed. The earlier [two-clock join at 143](https://github.com/eliottcassidy2000/math/blob/37f3683add0dc7c055b017918ab16db25db71fda/research/cauchy-named-31-reserve-at-most-140-progressions.md) fixes the middle clock instead; here saturation removes a whole clock without a pair-mask join at all. The [local-to-global fill atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) explains the key distinction: equal color totals do not assert that named remaining pairs can be made disjoint. Neither residual profile is decided here.

## Standalone JavaScript replay

```js
const deck=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const N=31,sc=[1,3,5],md=x=>(x%N+N)%N,key=(a,b)=>Math.min(a,b)*N+Math.max(a,b);
const dist=(a,b)=>Math.min(md(a-b),md(b-a)),tri=t=>t.slice().sort((a,b)=>a-b).join(",");
const gone=new Set;
for(const bank of deck)for(const t of bank)for(let s=0;s<N;s++)gone.add(tri(t.map(x=>md(x+s))));
if(4495-gone.size!==930)throw Error("wrong reserve");
const es=sc.map(c=>Array.from({length:5},(_,i)=>Array.from({length:N},(_,a)=>key(a,md(a+c*2**i)))).flat());
const color=Array(961).fill(-1);es.forEach((arr,c)=>arr.forEach(e=>color[e]=c));
const ids=[[],[],[]];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)if(!gone.has(tri([a,b,c]))){
 const E=[key(a,b),key(a,c),key(b,c)],V=E.map(e=>color[e]);
 if(new Set(V).size===1)continue;
 const i=V.findIndex(v=>V.filter(w=>w===v).length===1);
 if(i<0||V.some((w,j)=>j!==i&&w!==(V[i]+2)%3))throw Error("wrong mixed bank");
 ids[V[i]].push({e:E[i],F:E.filter((_,j)=>j!==i)});
}
if(ids.some(x=>x.length!==155||new Set(x.map(y=>y.e)).size!==155))throw Error("singleton bank");
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
const orders=perm([1,2,3,4]).map(p=>[0,...p]);
const prog=sc.map(c=>Array.from({length:5},(_,i)=>Array.from({length:N},(_,a)=>{
 let b=md(a+c*2**i),d=md(b+c*2**i);return [key(a,b),key(b,d),key(a,d)];
})).flat());
function solver(Y,Z,pre){
 const used=new Set(pre), names=[...es[Y],...es[Z]].filter(e=>!used.has(e)), n=names.length;
 const map=new Map(names.map((e,i)=>[e,i+1])), L=[],R=[],U=[],D=[],C=[],sz=[],row=[],group=[];
 for(let i=0;i<=n;i++){L[i]=(i+n)%(n+1);R[i]=(i+1)%(n+1);U[i]=D[i]=C[i]=i;sz[i]=0;}
 function add(E,g){
  if(E.some(e=>!map.has(e)))return;
  let r=group.length;group.push(g);let base=C.length;
  for(let i=0;i<3;i++){
   let a=base+i,c=map.get(E[i]);C[a]=c;row[a]=r;U[a]=U[c];D[a]=c;D[U[c]]=a;U[c]=a;
   L[a]=base+(i+2)%3;R[a]=base+(i+1)%3;sz[c]++;
  }
 }
 for(const p of prog[Y])add(p,0);for(const p of prog[Z])add(p,1);for(const b of ids[Z])add([b.e,...b.F],2);
 function cover(a){
  L[R[a]]=L[a];R[L[a]]=R[a];
  for(let i=D[a];i!==a;i=D[i])for(let j=R[i];i!==j;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];--sz[C[j]];}
 }
 function uncover(a){
  for(let i=U[a];i!==a;i=U[i])for(let j=L[i];i!==j;j=L[j]){++sz[C[j]];U[D[j]]=j;D[U[j]]=j;}
  L[R[a]]=a;R[L[a]]=a;
 }
 const k=[45,45,10];let nodes=0;
 function visit(){
  nodes++;
  if(R[0]===0){if(k.some(Boolean))throw Error("quota");throw Error("completion found");}
  let a=R[0];for(let j=R[a];j!==0;j=R[j])if(sz[j]<sz[a]){a=j;if(sz[a]===0)return;}
  if(sz[a]===0)return;cover(a);
  for(let i=D[a];i!==a;i=D[i]){
   let g=group[row[i]];if(!k[g])continue;k[g]--;
   for(let j=R[i];j!==i;j=R[j])cover(C[j]);visit();
   for(let j=L[i];j!==i;j=L[j])uncover(C[j]);k[g]++;
  }
  uncover(a);
 }
 visit();return nodes;
}
const result=[];
for(let X=0;X<3;X++){
 let Y=(X+1)%3,Z=(X+2)%3, idx=new Map(ids[X].map(x=>[x.e,x.F])),clean=0,nodes=0;
 for(const o of orders){
  let s=0, pre=o.flatMap(i=>{let v=md(s+sc[X]*2**i),e=key(s,v);s=v;return idx.get(e);});
  if(s!==0)throw Error("not a cycle");
  if(new Set(pre).size!==10)continue;
  clean++;nodes+=solver(Y,Z,pre);
 }
 result.push([clean,nodes]);
}
if(JSON.stringify(result)!=="[[11,610753],[8,666536],[18,329385]]")throw Error(JSON.stringify(result));
console.log(result);
```
