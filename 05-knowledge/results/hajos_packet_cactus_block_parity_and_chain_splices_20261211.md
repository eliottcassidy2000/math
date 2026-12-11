# Hajós packet cacti: parity slack, real port edges, and bow-tie splices

This strengthens the [two-terminal packet reduction](https://github.com/eliottcassidy2000/math/commit/91b63065c7c619dbf1d0752683b3f5ae7bfb0814). Let a connected simple cactus scaffold have each edge replaced by a simple two-port packet, with disjoint interiors. The result is confined to this interface and is not the unrestricted Hajós conjecture. See [Fuchs–Gellert–Heinrich](https://arxiv.org/abs/1705.07066) for the general conjecture and a separate pathwidth result.

Write $D_e$ for packet interior size. Assume the glued graph is even. Each packet has all interior degrees even, hence the two port degrees have the same parity. Call the packet odd when both port degrees are odd. For each even packet assume a cycle decomposition of size at most `floor((D_e+1)/2)`. For an odd packet assume this bound for the even graph obtained by toggling the actual port edge `uv`. Then **the glued graph satisfies Hajós** under the all-odd block condition below, provided each all-even scaffold cycle has at least one of these certifications:

1. A packet on it has even $D_e$.
2. A packet has $c_e(0)$ at most one below its local budget.
3. Every packet on it has a decomposition within its local budget containing a chain of cycles that joins its two ports. Consecutive chain cycles meet in exactly one vertex, those meeting vertices are distinct, and nonconsecutive chain cycles are vertex-disjoint. The two ports are in the first and last chain cycles, and lie in no other chain cycle. One cycle through both ports is allowed.

In (2), for instance, a disconnected even packet has the required slack if $D_e$ is odd and each component meets its own Hajós bound, counting isolated vertices as order one. This instance follows by summing the component bounds and using at least two components.

## Proof

First deal with each block of the scaffold separately. Each block is a bridge or a cycle. Counting the packet interiors and scaffold vertices in a block gives its lifted vertex number $N_B$, whether or not the lifted block itself is connected. Because scaffold blocks glue in a tree along single vertices, the total order is $N=1+\sum_B(N_B-1)$. Thus summing any block decompositions of size at most `floor((N_B-1)/2)` achieves `floor((N-1)/2)`. For a one-vertex scaffold with no edges there is nothing to decompose.

The set of odd scaffold edges is even: at each scaffold vertex the sum of the packet port degrees is even. In a cactus an even set of edges is a union of whole cycles, so all bridges are even, and each cycle block is either all odd or all even. A bridge already meets its block budget by hypothesis.

An odd packet opens up into exactly one simple port path and at most `floor((D_e+1)/2)` local cycles. If the port edge was absent, add it, take the unique cycle of the supplied decomposition containing it, and delete the virtual edge from that cycle. This in fact costs at most one below the budget in local cycles. If the port edge was present, simply remove it before the local decomposition and expose the actual edge as a path of length one. To keep the accounting uniform, in a scaffold cycle with $\ell$ odd packets write $E=\#\{e:D_e\text{ even}\}$, and let $A$ count absent port edges. Using these paths to form one scaffold cycle has cost at most
$
1+\sum_e\left\lfloor\frac{D_e+1}{2}\right\rfloor-A.
$
Compare this with the block budget for order $D+\ell$, with $D=\sum_eD_e$. The resulting sufficient condition is **$A+\lceil E/2\rceil\ge2$**.

Accordingly, the theorem's assumption on the all-odd blocks is that **each all-odd cycle has $A+\lceil E/2\rceil\ge2$** (or already has a supplied Hajós-size block decomposition). This includes the original all-absent case, but also permits real odd port edges. It is a sufficient condition, not necessary.

For an all-even cycle, again put $D=\sum_eD_e$ and let $E$ have the same meaning. The exact surplus of the sum of packet budgets over the individual block budget is
$
\sum_e\left\lfloor\frac{D_e+1}{2}\right\rfloor-
\left\lfloor\frac{D+\ell-1}{2}\right\rfloor
=1-\lceil E/2\rceil .
$
It is therefore enough to find one unit of slack **only** if every packet has odd interior size. Conditions (1) and (2) handle this directly. For (3), cut each chain cycle at its input and output meeting vertices (the port at the outside ends); the two arcs per chain cycle concatenate into two simple edge-disjoint port paths. A path cannot repeat a vertex, because chain intersections are exactly the successive joins. The two paths may meet each other at the joins; that is harmless. Splice the two path copies around the scaffold, using one path from each packet per macro cycle. Each lifted macro cycle is simple, and saves at least $\ell-2\ge1$ against the sum of local cycle counts, since at least one local cycle per packet was opened. No projected digon is used. This proves the stated closure under the all-odd checks and the three all-even alternatives.

## Boundary examples

- A triangle of bow-tie packets (two triangles meeting at a hub, one port in each triangle) has 12 vertices and optimum **two** cycles. None of its packets has a local cycle through both ports, so the earlier sufficient test does not apply. Its two lifted cycles share the packet hubs, but neither lifted cycle repeats a hub.
- If two bow-ties and an even triangle packet with an isolated second port are used, one cannot splice. With four vertices in the latter packet (even $D_e$), the 11-vertex glued graph has exactly five cycles, paid by parity. Adding an isolated interior vertex to make that packet's $D_e$ odd leaves the exact count five, paid instead by its local slack.
- A triangle of odd packets each consisting of a triangle through the first port and a real port edge has nine vertices and four cycles. Here $A=0,E=3$, and the individual block budget is met exactly.

The crossover is the earlier archive's [ring scaffold bookkeeping](https://github.com/eliottcassidy2000/math/commit/ef1c5e80bf29692cd8ee1f30eb75762380ac13d9) plus the observation from the [weighted opposite-parity path triangle](https://github.com/eliottcassidy2000/math/commit/b43bde74) that a global parity charge can get smaller when evaluated on the correct local cell. Here the right cells are lifted scaffold blocks, not the whole scaffold.

## Exact replay

The exhaustive edge-partition replay uses the earlier packet checker, adds the four boundary examples, and checks all 8,184 parity words of lengths 3 through 12.

```js
const a=(function(){

function local(n,E,ports){
 const ad=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{ad[u].push([v,i]);ad[v].push([u,i]);});
 const cycles=new Set(), paths=new Set();
 for(let s=0;s<n;s++){
  function visit(u,seen,mask,len){
   for(const [v,e] of ad[u]){
    if(v===s&&len>=2){cycles.add(mask|1<<e);continue;}
    if(v<s||(seen>>v&1))continue;visit(v,seen|1<<v,mask|1<<e,len+1);
   }
  }visit(s,1<<s,0,0);
 }
 if(ports){
 const [s,t]=ports;
 function walk(u,seen,mask){if(u===t){paths.add(mask);return;}
  for(const [v,e] of ad[u])if(!(seen>>v&1))walk(v,seen|1<<v,mask|1<<e);
 }walk(s,1<<s,0);
 }
 const C=[...cycles],P=[...paths],memo=new Map();
 function f(m,k){if(!m)return k?999:0;if(k<0)return 999;
  const key=10*m+k;if(memo.has(key))return memo.get(key);
  const bit=m&-m;let z=999;
  for(const e of C)if((e&bit)&&(e&m)===e)z=Math.min(z,1+f(m^e,k));
  if(k)for(const e of P)if((e&bit)&&(e&m)===e)z=Math.min(z,f(m^e,k-1));
  memo.set(key,z);return z;
 }
 return Array.from({length:E.length+1},(_,k)=>f((1<<E.length)-1,k));
}
const D={split:{n:5,E:[[0,2],[2,3],[3,0]]},
edgeOdd:{n:4,E:[[0,1],[0,2],[2,3],[3,0]]},
flat:{n:4,E:[[0,2],[2,3],[3,0]]},cycle:{n:4,E:[[0,2],[2,1],[1,3],[3,0]]},
 bow:{n:5,E:[[0,2],[2,3],[3,0],[1,2],[2,4],[4,1]]},
 path:{n:3,E:[[0,2],[2,1]]},
 odd:{n:5,E:[[0,2],[2,1],[2,3],[3,4],[4,2]]}};
const F=Object.fromEntries(Object.entries(D).map(([k,{n,E}])=>[k,local(n,E,[0,1]).map(x=>x===999?null:x)]));
function check(H,types,cycleGroups){
 let n=H.reduce((z,[a,b])=>Math.max(z,a+1,b+1),0),E=[];
 for(let j=0;j<H.length;j++){const [u,v]=H[j],p=D[types[j]],base=n;
 E.push(...p.E.map(e=>e.map(k=>k===0?u:k===1?v:base+k-2)));n+=p.n-2;}
 const direct=local(n,E,null)[0];let formula=0,done=new Set();
 for(const C of cycleGroups){let b=999;for(let k=0;k<8;k++){
  const a=C.map(e=>F[types[e]][k]);if(a.every(x=>Number.isInteger(x)))b=Math.min(b,k+a.reduce((z,x)=>z+x,0));
 }formula+=b;for(const e of C)done.add(e);}
 for(let i=0;i<H.length;i++)if(!done.has(i))formula+=F[types[i]][0];
 if(direct!==formula)throw Error("packet formula");
 return {n,m:E.length,cycles:direct};
}
const ring=[[0,1],[1,2],[2,0]],chain=[[0,1],[1,2]],double=[[0,1],[1,2],[2,0],[0,3],[3,4],[4,0]];

const rows=[
 check(ring,["bow","bow","bow"],[[0,1,2]]),
 check(ring,["bow","flat","bow"],[[0,1,2]]),
 check(ring,["bow","split","bow"],[[0,1,2]]),
 check(ring,["edgeOdd","edgeOdd","edgeOdd"],[[0,1,2]])
];
if(rows.map(x=>x.cycles).join()!=="2,5,5,4") throw Error(JSON.stringify(rows));
if(F.bow[2]!==0||F.flat[2]!==null||F.split[2]!==null||F.edgeOdd[1]!==1)throw Error("profile");
let parityChecks=0;
for(let l=3;l<=12;l++)for(let mask=0;mask<1<<l;mask++){
 let d=0,s=0,e=0;
 for(let i=0;i<l;i++){ const D=1+(mask>>i&1); d+=D;s+=Math.floor((D+1)/2);e+=D%2===0; }
 if(s-Math.floor((d+l-1)/2)!==1-Math.ceil(e/2))throw Error("parity");
 parityChecks++;
}
return {rows,parityChecks};
})();
console.log(a);
```
