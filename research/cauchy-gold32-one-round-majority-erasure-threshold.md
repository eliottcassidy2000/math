# The one-round Gold32 majority bank tolerates exactly two order erasures

[Euler's 72-order census](https://github.com/eliottcassidy2000/math/blob/e9faca8c087e0b26501ab2ee31a8c076f850ccb7/research/euler-gold32-convex-majority-one-round-census.md) obtains all 176 orientations by coordinatewise majority of three distinct linear extensions. How many original orders can an adversary erase before some output no longer has a one-round representation?

**Exactly two erasures can always be tolerated.** Three can kill any of 12 targets, including eight one-cycle targets. This differs from [erasing bridges only](https://github.com/eliottcassidy2000/math/blob/218ac1dd5add7b6c595cf2155858fa30b3d8925e/research/heraclitus-gold32-median-regeneration-after-bridge-erasure.md); here arbitrary original orders may be erased, and repeated inputs and nested majority are forbidden.

The exact destruction thresholds, in units of erased orders, are:

| Cycles | Witness triples | Minimum erasures | Targets |
|---|---:|---:|---:|
| 1 | 70 | 3 | 4 |
| 1 | 92 | 6 | 4 |
| 1 | 106 | 3 | 4 |
| 1 | 132, 136, or 196 | 6 | 12 each |
| 1 | 308 | 12 | 4 |
| 2 | 24 | 3 | 4 |
| 2 | 36 | 4 | 12 |
| 2 | 52 | 4 | 24 |
| 2 | 60 | 6 | 12 |

For the 72 transitive targets, the thresholds are 6 for 24 targets, 8 for 36, and 12 for 12. In particular, 106 witnesses can be just as fragile as 24, and more fragile than 36. For the 106-witness target with bit mask 451 in the code's convention, deleting orders 023415, 230415, 302415 hits every triple. Three disjoint witnesses are (012345,230415,302451), (012354,230451,302415), and (023415,123045,302541), so two deletions cannot hit them all.

## Exact verification

For each target the witness triples form a 3-uniform hypergraph. Its minimum vertex-cover number is precisely the destruction threshold. Begin with the greedy cover as an upper bound. Pick an uncovered edge; any cover must take one of its three vertices. Recurse on those branches. Two independent integral lower bounds for the residual cover are edges divided by maximum degree (rounded up) and the size of any found disjoint packing. Neither bound requires that the packing be maximum. The replay enumerates all triples and verifies the resulting covers. This certifies one-round fragility only; it is not a test of eventual majority recovery.

## Archive transfers

- [Heawood face charge and needle obstruction](https://github.com/eliottcassidy2000/math/blob/f54ef60357109b548b48f173e6f9ffd66f2abb14/01-canon/theorems/THM-850-chi7-face-charge-cyclotomic-law.md): retain named incidence before testing a small observation or deletion budget; a fiber total hides the concentrated sites.
- [Seven-sector permanent](https://github.com/eliottcassidy2000/math/blob/36db4c794c9fef43ba1713cb2c2fdb1858555c17/01-canon/theorems/THM-699-support6-kernel-is-a-root-of-unity-permanent.md): the counting argument isolates surviving terms by their supports. Here keeping actual triple supports instead of their total exposes the hitting-set obstruction.
- [Square-class tournament decorations](https://github.com/eliottcassidy2000/math/blob/6ce7838d11e510708b1ab9ed0de418fc4e281c49/05-knowledge/results/quasirandom_arithmetic_structure_20261029/PROOFS.md): feasibility and frequency of a mark are distinct from adversarial resilience. This model makes the distinction exact, without a claim about prime adjacency.

```js
const n=6,rows=[];
function gen(S){if(S.length===6){const P=S.map((_,i)=>S.indexOf(i));if(![0,2,3].every(x=>[4,5].every(y=>P[x]<P[y])))return; rows.push(S);return;}for(let i=0;i<6;i++)if(!S.includes(i))gen([...S,i]);}gen([]);
const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!([0,2,3].includes(i)&&[4,5].includes(j)))pairs.push([i,j]);
const mask=S=>pairs.reduce((x,[a,b],i)=>x|((S.indexOf(a)<S.indexOf(b)?1:0)<<i),0);
const A=rows.map(mask),set=new Set(A),M=new Map;
for(let x=0;x<A.length;x++)for(let y=x+1;y<A.length;y++)for(let z=y+1;z<A.length;z++){
 const a=A[x],b=A[y],c=A[z],m=(a&b)|(b&c)|(c&a);if(!M.has(m))M.set(m,[]);M.get(m).push([x,y,z]);
}
function cycles(x){const adj=(i,j)=>i<j?(pairs.findIndex(([a,b])=>a===i&&b===j)<0||((x>>pairs.findIndex(([a,b])=>a===i&&b===j))&1)===1):!adj(j,i);let c=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)if(adj(i,j)===adj(j,k)&&adj(j,k)===adj(k,i))c++;return c;}

function cover(E){
 const n=A.length, d=Array(n).fill(0);for(const e of E)for(const i of e)d[i]++;
 let U=E,ans=[];while(U.length){const f=Array(n).fill(0);for(const e of U)for(const i of e)f[i]++;const i=f.indexOf(Math.max(...f));ans.push(i);U=U.filter(e=>!e.includes(i));}
 let nodes=0;
 function go(E, path){
  if(!E.length){if(path.length<ans.length)ans=path;return;}
  if(++nodes>1e6)throw Error("deep");
  if(path.length>=ans.length-1)return;
  const d=Array(n).fill(0);for(const e of E)for(const i of e)d[i]++;
  if(path.length+Math.ceil(E.length/Math.max(...d))>=ans.length)return;
  let hit=0n,pack=0;
  const edges=E.slice().sort((a,b)=>a.reduce((s,i)=>s+d[i],0)-b.reduce((s,i)=>s+d[i],0));
  for(const e of edges){const w=e.reduce((m,x)=>m|1n<<BigInt(x),0n);if((hit&w)===0n){hit|=w;pack++;}}
  if(path.length+pack>=ans.length)return;
  const edge=edges.at(-1).slice().sort((a,b)=>d[b]-d[a]);
  for(const x of edge)go(E.filter(e=>!e.includes(x)),[...path,x]);
 }
 go(E,[]);
 return [ans,nodes];
}

const expect={"0/6":24,"0/8":36,"0/12":12,"2/24/3":4,"2/36/4":12,"2/52/4":24,"2/60/6":12,"1/70/3":4,"1/92/6":4,"1/106/3":4,"1/132/6":12,"1/136/6":12,"1/196/6":12,"1/308/12":4},out={};
for(const [m,E] of M){
 const c=cycles(m),[v]=cover(E);
 if(E.some(e=>!e.some(i=>v.includes(i))))throw Error("bad cover");
 const k=c?c+"/"+E.length+"/"+v.length:"0/"+v.length;
 out[k]=(out[k]||0)+1;
}
if(A.length!==72||M.size!==176||Object.keys(out).length!==Object.keys(expect).length||
 Object.entries(expect).some(([k,v])=>out[k]!==v))throw Error(JSON.stringify(out));
console.log(out);
```
