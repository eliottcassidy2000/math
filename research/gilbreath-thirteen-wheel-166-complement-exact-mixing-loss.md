# Exactly 160 rows survive a genuine mix of the fixed thirteen-wheel bank

For [Brouwer's published 166-row weight-six bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) and its **exact, unpermuted complement**, the largest bank taking at least one row from each side has **160 rows**. There are exactly two equality cases, exchanged by complement. Each takes only the exceptional row `093C` on one side (its corresponding complement `16C3` on the other orientation) and takes every compatible row on the opposite side. If both sides must supply at least two rows, the upper bound is **159**. These statements concern just this fixed two-bank union, not the global 166–198 bracket.

## Reduction to separators with named endpoints

The [previous barrier](https://github.com/eliottcassidy2000/math/blob/dcb645f15b1ad60d648307be182a55de8fb221a9/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) finds a perfect matching in the bipartite conflict graph: left row X conflicts with the right complement of Y precisely when |X ∩ Y| ≤ 1. Contract the matched pairs. Draw a directed arc from pair i to pair j when the left side of pair i conflicts with the right side of pair j; the loops from matched edges can be omitted. An independent choice contains at most one endpoint of each pair. Its loss from 166 is precisely the number of completely absent pairs.

Force retention of a left row in pair s and a right row in pair t. Every directed s→t path must contain an absent internal pair: otherwise the choice of left propagates by conflict along the whole path. Conversely, delete an internal vertex separator. Choose the left side at all vertices reachable from s in the remaining graph and the right side everywhere else. This realizes the separator size as the loss. Thus the minimum loss for the forced pair is exactly a directed internal vertex cut, not merely a connectivity test. This is the same distinction as the archive's [named private holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-span-and-private-holes.md): the address of the missing row matters, not just the number of conflicts.

## Exact replay and equality

Split each paired vertex into an in/out vertex with unit internal capacity; original arcs have capacity 166. Run integral augmentations from s-out to t-in, capping at seven. The omission of conflicting pairs is justified because no independent choice retains them. All **25,600** nonconflicting ordered left/right pairs were tested. Exactly **317** cuts have size six; the other **25,283** have size at least seven. Every size-six cut test involves `093C` on at least one of its two forced rows (identifying right rows by their names *before* complementing).

Consequently a 160-row mix cannot contain a non-exceptional row on each side; one side consists solely of its exceptional row. That row has seven conflicts, so taking every remaining opposite row gives 1+159=160 and is the only way to achieve equality in that orientation. If each side contributes at least two rows, choose a non-exceptional row from each to obtain the 159 ceiling.

Save the [published bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) and give its path to this Node replay. The cap makes the `7` bucket an inequality, not an exact cut size.

```js
const raw = require("node:fs").readFileSync(process.argv[2], "utf8")
  .split(/\r?\n/).map(s=>s.trim()).filter(s=>/^[0-9a-f]+$/i.test(s)).join("");
const A=raw.match(/.{4}/g).map(s=>parseInt(s,16));
if(A.length!==166 || new Set(A).size!==166 || A.some(x=>x.toString(2).split("1").length!==7))
  throw Error("input");
function run(A){
 const n=A.length,pc=new Uint8Array(8192);for(let x=1;x<pc.length;x++)pc[x]=pc[x>>1]+(x&1);
 const E=A.map(a=>A.flatMap((b,j)=>pc[a&b]<2?[j]:[])),match=new Int16Array(n).fill(-1);
 function aug(i,seen){for(const j of E[i])if(!seen[j]){seen[j]=1;if(match[j]<0||aug(match[j],seen)){match[j]=i;return true;}}return false}
 for(let i=0;i<n;i++)if(!aug(i,new Uint8Array(n)))throw Error('no matching');
 const inv=new Int16Array(n);match.forEach((i,j)=>inv[i]=j);
 const v=2*n,N=Array.from({length:v},()=>[]),from=[],to=[],orig=[];
 function edge(i,j,c){N[i].push(to.length);N[j].push(to.length+1);from.push(i,j);to.push(j,i);orig.push(c,0)}
 for(let i=0;i<n;i++)edge(2*i,2*i+1,1);
 for(let i=0;i<n;i++)for(const j of E[i])if(i!==match[j])edge(2*i+1,2*match[j],166);
 const queue=new Int16Array(v),parent=new Int16Array(v),caps=new Int16Array(orig),dist={};
 function reach(s,reverse){parent.fill(-1);parent[s]=-2;queue[0]=s;let en=1;for(let i=0;i<en;i++)for(const e of N[queue[i]])if(caps[reverse?e^1:e]>0&&parent[to[e]]===-1){parent[to[e]]=e;queue[en++]=to[e];}return Array.from(queue.slice(0,en));}
 let checked=0,six=[],min=166;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const w=match[j];if(w===i||E[i].includes(j))continue;
  checked++;caps.set(orig);const s=2*i+1,t=2*w;let f=0;for(;f<7;f++){
    parent.fill(-1);parent[s]=-2;queue[0]=s;let en=1;
    for(let k=0;k<en&&parent[t]===-1;k++)for(const e of N[queue[k]])if(caps[e]>0&&parent[to[e]]===-1){parent[to[e]]=e;queue[en++]=to[e];if(to[e]===t)break;}
    if(parent[t]===-1)break;
    for(let p=t;p!==s;){const e=parent[p];caps[e]--;caps[e^1]++;p=from[e];}
  }dist[f]=(dist[f]??0)+1;min=Math.min(min,f);
  if(f===6){
   const small=reach(s,false),opp=reach(t,true);
   six.push([i,j,small.filter(a=>a%2).length,opp.filter(a=>a%2===0).length]);
  }
 }
 return {checked,min,dist,six,mask:A[54]};
}
const r=run(A);
if(r.checked!==25600 || r.dist[6]!==317 || r.dist[7]!==25283 || r.min!==6
   || r.mask!==0x093c || r.six.some(([i,j])=>A[i]!==0x093c&&A[j]!==0x093c)
   || A.filter(x=>(x&0x093c).toString(2).split("1").length<=2).length!==7)
  throw Error(JSON.stringify(r));
console.log(r.checked,r.dist,r.mask.toString(16));
```
