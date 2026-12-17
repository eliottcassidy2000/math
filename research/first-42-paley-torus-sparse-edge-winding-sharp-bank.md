# Sharp sparse physical-edge banks for the Paley torus windings

The [full physical-edge distance](https://github.com/eliottcassidy2000/math/blob/5160624691a31c930a388e1bf0b788b7f83e67c6/research/ramanujan-paley-torus-shared-edge-syndrome-sharp-distance-six.md) yields two-error correction on all 21 edges. To correct **one** wrong edge, the least fixed bank has **12 physical edges**; exactly **140** such banks attain the minimum. Nine edges may be omitted. The all-regime result is below. We recover the two periods, not the entire gauge cochain. The only clean-data assumption is that the true edge reports have the fourteen facial sums zero; these sums are not provided as separate clean measurements.

| Distance required | Minimum observed edges | Number of minimum banks | Orbit sizes under the 42 signed affine maps |
|---:|---:|---:|---|
| 1 | 5 | 42 | 42 |
| 2 | 8 | 126 | 42, 42, 42 |
| 3 | 12 | 140 | 14, 21, 21, 42, 42 |
| 4 | 15 | 63 | 7, 14, 21, 21 |
| 5 | 19 | 21 | 21 |
| 6 | 21 | 1 | 1 |

Distance d is sufficient and necessary against t changes and s located erasures exactly when d≥2t+s+1. For example d=3 is one error, d=4 one error plus one erasure, d=5 two errors. One minimum one-error bank is
```
01 02 04 05 06 12 13 14 15 16 25 35
```
where ij is the unordered physical edge. The 42 clean optimal banks are one regular orbit under signed affine permutations of the primal vertices. This gives another actual action underlying 42, not an identification with Mondrian tiles or Catalan triangulations.

## Relative distance equals the cheapest visible nonzero-winding simple cycle

Orient the dual Heawood edges using the consistently oriented faces as in the full-edge proof. A closed difference of two valid reports corresponds to a divergence-free dual flow. Any such flow supported on an edge set H decomposes into fundamental cycles from a spanning forest of H, with coefficients in the report group: subtract the circulation matching each chord's coefficient, then a divergence-free flow on a forest is zero by leaf deletion. If the period difference is nonzero, at least one simple cycle in this decomposition has a nonzero period. Its visible edge support is contained in that of the difference.

For the converse, the exact enumeration of the Heawood cycles checks that every homologically nonzero simple cycle has a *primitive* integral period pair. Thus a nonzero coefficient in any nontrivial abelian report group yields at least one nonzero period (Bézout), with support exactly the cycle. This includes coefficient groups with torsion. Hence for observed bank B, the exact relative distance is min_C |C∩B| over integral nonzero-winding simple dual cycles C. If the distance is at most 2t+s, take a minimizing cycle cochain and the zero cochain as the two possible truths, erase up to s of the differences and split the others between the two error allowances. If the distance exceeds 2t+s, any two truths compatible with one received word have the same periods.

## Finite certificate

The [Paley torus and winding basis](https://github.com/eliottcassidy2000/abstract-structures/blob/484478eaddb43fd1a0fdf49ab794381df6adf7a1/abstract-concepts/paley-seven-fano-frieze-two-integral-periods.md) fixes the cell complex. The replay uses the integer period tests (0,1,2,0) and (0,2,4,0) as in the full-edge proof, enumerates every unoriented simple dual cycle once, and verifies the primitive condition. There are 21, 21, 63, 42, and 24 nonzero-winding cycles of lengths 6, 8, 10, 12, 14, respectively. Enumerating all 21-bit masks by increasing population until each distance is reached certifies both optimality and count. The affine orbit computation uses x↦ax+b modulo 7, including the reversals for nonresidue a. This is a finite measurement theorem, not an assertion about arbitrary surfaces or noisy derived face checks.

```js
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

const T=[V(0,1,2),V(0,2,4)], cycles=[];
function walk(root,path,edges,u){
 for(const [v,e] of adj[u]){
  if(v===root&&path.length>=3){
   if(path[1]<u){
    const h=[...edges,e],g=T.map(t=>h.reduce((sum,b,i)=>sum+t[b]*s[path[i]]*f[path[i]][b],0));
    if(g.some(x=>x))cycles.push({mask:h.reduce((m,e)=>m|(1<<e),0),len:h.length,g});
   }
  }else if(v>root&&!path.includes(v))walk(root,[...path,v],[...edges,e],v);
 }
}
for(let i=0;i<14;i++)walk(i,[i],[],i);
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const cmp=(a,b)=>a.len-b.len;
cycles.sort(cmp);
const max=1<<21;
const rows=[],orbit=[];function act(z,a,b){let x=0; for(let j=0;j<21;j++)if(z>>j&1){const [u,v]=E[j];x|=1<<id((a*u+b)%7,(a*v+b)%7);}return x;}
for(let dist=1;dist<=6;dist++){
 for(let sz=dist;sz<=21;sz++){
  let count=0,wit=null;const win=[];
  for(let z=(1<<sz)-1;z<max;){
   if(cycles.every(c=>w(c.mask&z)>=dist)){if(!count)wit=z;count++;win.push(z);}
   const low=z&-z,hi=z+low;z=hi+(((hi^z)>>>2)/low>>>0);
  }
  if(count){const set=new Set(win),sizes=[];for(const z of win){if(!set.has(z))continue;const O=new Set();for(let a=1;a<7;a++)for(let b=0;b<7;b++)O.add(act(z,a,b));for(const x of O){if(!set.delete(x))throw Error('orbit');}sizes.push(O.size);}orbit.push(sizes.sort((a,b)=>a-b));rows.push({dist,sz,count,wit,edges:E.filter((_,j)=>wit>>j&1).map(x=>x.join(""))});break;}
 }
}
const output={orbit,hist:cycles.reduce((h,c)=>(h[c.len]=(h[c.len]??0)+1,h),{}),rows,primitive:cycles.every(({g:[a,b]})=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a===1;})};
if(!output.primitive||output.rows.map(x=>x.sz).join()!=="5,8,12,15,19,21"||output.rows.map(x=>x.count).join()!=="42,126,140,63,21,1")throw Error("bank census");
console.log(output);
```
