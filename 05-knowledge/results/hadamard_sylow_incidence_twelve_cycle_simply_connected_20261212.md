# Filling the Sylow incidence 12-cycles kills the fundamental group

Take the 1,750 Sylow triangles and the 1,750 Sylow lines from the 12-neighbor repair relation. In the 4-regular bipartite incidence graph fill every simple 12-cycle with a disk. **The resulting complex is simply connected.** The finite certificate uses the noncommutative edge words, not just homology. The complex is homotopy equivalent to a wedge of 106,749 two-spheres.

## One-occurrence certificate

Contract a BFS spanning tree. The 7,000 edges on 3,500 vertices leave 3,501 free generators. For each starting Sylow vertex, list nonbacktracking paths of length six to each common endpoint. Two distinct such paths with a common endpoint trace a simple 12-cycle. Girth twelve excludes repetitions in a path and any common internal vertex between the two paths. Use the cotree-edge support of each disk.

If a disk has precisely one surviving cotree edge, its boundary word has precisely one occurrence of the associated generator (possibly inverted) after all generators already proved trivial are removed. Thus that generator is trivial. Keep updating disks and deleting such generators. This operation does not use a commutative cancellation or merely a rank test.

The replay obtains all 3,501 deletions from the first 84 starting Sylow vertices in its indexing: 31,752 paired-path visits, 29,160 distinct support rows. The 3,501 selected faces alone give a contractible spanning certificate after collapsing the tree, by simple connectivity and Euler characteristic one. Using all 110,250 faces gives Euler characteristic 106,750. A simply connected two-complex with that Euler characteristic is a wedge of 106,749 two-spheres up to homotopy: its H₂ is free, so choose sphere maps by Hurewicz and apply the homological Whitehead theorem.

## Replay

Start with the repair adjacency Z (called Q in the [repair walk replay](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb)). On its edges take exactly those with two common repair neighbors, and recover the four-point lines. The replay explicitly checks girth at least twelve using the radius-five nonbacktracking paths.


```js
{
const n=Z.length,
L=Z.map((r,i)=>r.filter(j=>r.filter(x=>Z[j].includes(x)).length===2));
if(L.some(q=>q.length!==12))throw Error('L');
const lines=new Map();for(let i=0;i<n;i++)for(const j of L[i])if(i<j){
 const s=[i,j,...L[i].filter(k=>L[j].includes(k))].sort((a,b)=>a-b);
 if(s.length!==4||s.some(x=>s.some(y=>x!==y&&!L[x].includes(y))))throw Error('line');
 lines.set(s.join(','),s);}
const F=[...lines.values()],g=Array.from({length:2*n},()=>[]),E=[];
for(let j=0;j<n;j++)for(const i of F[j]){g[i].push([j+n,E.length]);g[j+n].push([i,E.length]);E.push([i,j+n]);}
if(F.length!==n||g.some(r=>r.length!==4))throw Error('levi');
const parent=Array(2*n).fill(-2),root=[0],tree=new Uint8Array(E.length);parent[0]=-1;
for(const x of root)for(const [y,e] of g[x])if(parent[y]===-2){parent[y]=x;root.push(y);tree[e]=1;}
if(root.length!==2*n)throw Error('connected');

const m=E.length,stamp=new Int32Array(2*n);
for(let r=0;r<2*n;r++){
 const marker=r+1;stamp[r]=marker;
 function ball(x,old,d){if(d===5)return;
  for(const [y] of g[x])if(y!==old){
   if(stamp[y]===marker)throw Error("girth below twelve");
   stamp[y]=marker;ball(y,x,d+1);
  }
 }
 ball(r,-1,0);
}
const seen=new Set(),C=[],live=[],at=Array.from({length:m},()=>[]),dead=tree.slice(),kill=[];
function put(a){a.sort((x,y)=>x-y);const s=a.join(',');if(seen.has(s))return;seen.add(s);
 const j=C.length;C.push(a);let q=0;for(const e of a)if(!dead[e]){q++;at[e].push(j);}live.push(q);if(q!==1)return;
 const Q=[j];for(const k of Q)if(live[k]===1){const e=C[k].find(i=>!dead[i]);if(e===undefined)throw Error('dead');
 dead[e]=1;kill.push(e);for(const h of at[e])if(--live[h]===1)Q.push(h);}
}
let visits=0,stop=0;
for(let r=0;r<n;r++){
 const V=new Map(),t=[];stop=r+1;
 function paths(u,last,j){if(j===6){let b=V.get(u);if(!b)V.set(u,b=[]);b.push(t.slice());return;}
  for(const [v,e] of g[u])if(v!==last){if(!tree[e])t.push(e);paths(v,u,j+1);if(!tree[e])t.pop();}
 }
 paths(r,-1,0);
 for(const b of V.values())for(let i=0;i<b.length;i++)for(let j=0;j<i;j++){visits++;put([...b[i],...b[j]]);}
 if(dead.every(Boolean))break;
}
if(!dead.every(Boolean)||kill.length!==3501)throw Error("not simply connected");
console.log({stop,visits,unique:C.length,killed:kill.length});
}
```
