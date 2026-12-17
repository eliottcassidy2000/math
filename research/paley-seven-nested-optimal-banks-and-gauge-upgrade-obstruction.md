# Optimal Paley banks can grow with the fault budget, but not always with the target

The [winding frontier](https://github.com/eliottcassidy2000/math/blob/c81ec769dddc053e037fd2c93ba6df61c8c18524/research/first-42-paley-torus-sparse-edge-winding-sharp-bank.md) and [full-repair frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/102686e568093f3996985530d657ee045faf54b3/concepts/guarded-computation/paley-seven-torus-exact-sparse-physical-edge-banks.md) have nested sequences of optimum banks: a lab can add observations when the required distance rises and remain optimal at every step. There are exactly **756 winding chains** and **27,216 full-repair chains** (labelled, not quotienting by symmetry), using all distances one through six. But changing the target at the same distance can make prior reads unusable in a minimum bank.

| Required distance | Winding optima that embed in a full-repair optimum | Number of winding/full containments |
|---:|---:|---:|
| 1 | 42 / 42 | 8,232 |
| 2 | 0 / 126 | 0 |
| 3 | 84 / 140 | 84 |
| 4 | 42 / 63 | 42 |
| 5 | 21 / 21 | 42 |
| 6 | 1 / 1 | 1 |

At distance two, every minimum eight-edge winding bank misses an entire gauge cycle. One new edge can give that cycle visible weight at most one, so **none** of these banks extends to the nine-edge full-repair optimum. Two new edges always suffice. At distance three, 84 of the 140 minimum winding banks extend by one edge (the extension is unique in each case); the other 56 need two. This is a concrete cost of confusing the reconstruction target with the fault budget.

## Why only six essential hexagons matter for the safe omission pair

For distance five and two omissions, a dual cycle of length at least eight retains at least six edges. Thus exactly one question remains: is there an essential dual hexagon through both omissions? The Heawood hexagons correspond to noncollinear triples of Fano points by taking the unique line through each successive pair, so there are C(7,3)−7=28. The seven boundaries of primal vertex stars carry zero winding. Take one essential hexagon, in primal edge names, H={01,04,05,13,34,46}; its integral winding is nonzero by the two period tests in the shared-edge proof. Its translates and their multiplications by 2 and 4 give 21 distinct essential hexagons (verify the images differ as edge sets), which accounts for all remaining hexagons.

Normalize the first omitted edge to 01 using an affine map. From those 21 images, the six containing 01 are
```
01 04 05 13 34 46     01 05 13 14 24 45
01 03 05 23 25 45     01 02 03 15 16 26
01 03 15 23 35 56     01 13 15 34 36 56
```
They contain every other edge except 06 and 12. Both give equal opposite steps through the common vertex. This recovers the [equal-step omission rule](https://github.com/eliottcassidy2000/math/blob/f1629e41d4e550841c508bcb5daade306e475076/research/paley-seven-noise-gluing-affine-orbit-and-three-cycle-law.md) from one named hexagon and the Fano count, not by testing banks.

## Chain replay

At each distance retain the exact optimal masks from the two frontiers. At the first layer assign each mask weight one; at each higher layer add the weights of the contained masks from the preceding layer. Every maximal chain contributes once at the full mask. The same subset comparison at one layer gives the fixed-distance upgrade census. The relative distance tests use essential dual cycles, whereas full-repair tests use every dual cycle. This is a finite observation theorem for the marked torus.

```js
const outcome=(()=>{
const Q=new Set([1,2,4]),N=x=>(x+7)%7,E=[];
for(let x=0;x<7;x++)for(let y=x+1;y<7;y++)E.push([x,y]);
const id=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const V=(a,b,c)=>{
 const q=Array(21).fill(0);
 for(const [x,y] of [[a,b],[b,c],[c,a]])q[id(x,y)]=x<y?1:-1;
 return q;
};
const f=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const s=[Q.has(N(b-a)),Q.has(N(c-b)),Q.has(N(a-c))];
 if(s.every(x=>x===s[0]))f.push(V(a,b,c));
}
const adj=Array.from({length:14},()=>[]);
for(let e=0;e<21;e++){
 const [u,v]=f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0);
 adj[u].push([v,e]);adj[v].push([u,e]);
}
const s=Array(14).fill(0);s[0]=1;const todo=[0];
for(const u of todo)for(const [v,e]of adj[u]){
 const t=-s[u]*f[u][e]*f[v][e];
 if(!s[v]){s[v]=t;todo.push(v);}else if(t!==s[v])throw Error("orient");
}

const T=[V(0,1,2),V(0,2,4)], cycles=[],all=[];
function walk(root,path,edges,u){
 for(const [v,e] of adj[u]){
  if(v===root&&path.length>=3){
   if(path[1]<u){
    const h=[...edges,e],g=T.map(t=>h.reduce((sum,b,i)=>sum+t[b]*s[path[i]]*f[path[i]][b],0));
    const row={mask:h.reduce((m,e)=>m|(1<<e),0),len:h.length,g};all.push(row);if(g.some(x=>x))cycles.push(row);
   }
  }else if(v>root&&!path.includes(v))walk(root,[...path,v],[...edges,e],v);
 }
}
for(let i=0;i<14;i++)walk(i,[i],[],i);
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const cmp=(a,b)=>a.len-b.len;
cycles.sort(cmp);
const max=1<<21;

const down=[];
for(let dist=1;dist<=6;dist++){
 for(let sz=dist;sz<=21;sz++){
  const win=[];
  for(let z=(1<<sz)-1;z<1<<21;){
   if(cycles.every(c=>w(c.mask&z)>=dist))win.push(z);
   const low=z&-z,hi=z+low;z=hi+(((hi^z)>>>2)/low>>>0);
  }if(win.length){down.push(win);break;}
 }
}
function chain(a,b){
 let count=new Map(a[0].map(z=>[z,1])), witness=new Map(a[0].map(z=>[z,[z]]));
 let row=[count.size], max=0;
 for(let i=1;i<a.length;i++){
  const nc=new Map(),nw=new Map();
  for(const v of a[i])for(const [u,k] of count)if((u&v)===u){nc.set(v,(nc.get(v)??0)+k);if(!nw.has(v))nw.set(v,[...witness.get(u),v]);}
  count=nc;witness=nw;row.push([...count.values()].reduce((x,y)=>x+y,0));
 }
 return {row,witness:witness.values().next().value};
}

const want=[8,9,13,15,20,21], D=[];
for(let i=0;i<6;i++){
 const win=[];for(let z=(1<<want[i])-1;z<1<<21;){
  if(all.every(c=>w(c.mask&z)>=i+1))win.push(z);
  const b=z&-z,h=z+b;z=h+(((h^z)>>>2)/b>>>0);
 }D.push(win);
}
const upgrades=down.map((A,i)=>{
 const H=Array(24).fill(0);let yes=0,pairs=0;
 for(const x of A){const k=D[i].filter(y=>(x&y)===x).length;if(k)yes++;pairs+=k;H[k]=(H[k]??0)+1;}
 return [yes,pairs,H.map((v,j)=>v?[j,v]:null).filter(Boolean)];
});
return {winding:chain(down),full:chain(D), upgrades};
})();
if(outcome.winding.row.join()!=="42,126,336,252,756,756"||
   outcome.full.row.join()!=="50421,3465,3780,4536,27216,27216"||
   outcome.upgrades.map(x=>x[0]).join()!=="42,0,84,42,21,1")throw Error("nested bank census");
console.log(outcome);
```
