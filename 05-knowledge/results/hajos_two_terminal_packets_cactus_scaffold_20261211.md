# Hajós cycle decompositions through two-terminal packets

The [pinned Conjectures.io task](https://conjectures.io/problems/fulloldproblemscatalog-hajoscycledecomposition-conjecture) asks for at most floor((n−1)/2) simple cycles in an edge partition of any nonempty finite simple even graph. This note proves an exact reduction for two-terminal packet graphs and a partial closure theorem for a cactus interface. It does **not** prove the unrestricted conjecture or claim a Lean proof. For existing general and special-class results, see [cycle decompositions of pathwidth-six graphs](https://arxiv.org/abs/1706.04334) and the [Erdős–Gallai linear-bound preprint](https://arxiv.org/abs/2610.07840v2).

## An exact interface formula

Let H be a simple scaffold graph. Replace each scaffold edge e=uv by a simple packet P_e whose only scaffold vertices are its ports u,v; all interior vertices are disjoint between packets. Let G be the glued graph, and suppose G is even. Write c_e(k) for the minimum number of internal simple cycles in an edge partition of P_e into internal cycles and exactly k simple u–v paths, with infinity for infeasible k.

For integers k_e≥0, put k_e labelled copies on each scaffold edge. Let d_H(k) be the minimum number of cycles partitioning those copies, with each cycle required to project to a **simple cycle of H of length at least three**. Again infeasibility is infinity. Then the exact minimum number of cycles in G is

    c(G) = min_k [ Σ_e c_e(k_e) + d_H(k) ].

For necessity, a simple cycle of G either lies in one packet or meets a packet in one path running between its two ports. A crossing cycle cannot repeat a scaffold vertex and cannot use the same packet twice. Its projected cycle is a simple scaffold cycle, with one path-copy for each edge. This produces a feasible term of the formula. Conversely, group the packet paths according to the scaffold cycle decomposition. Every scaffold cycle uses distinct packets and distinct ports, so its lifted concatenation is simple; the local cycles complete the partition.

The condition excluding digons is essential. Allowing two copies of a single edge to make a cycle would silently assume that two edge-disjoint port paths in the same packet have disjoint interiors. In the bow-tie packet (two triangles sharing a hub, one port in each triangle) the two paths both have to pass through the hub. That packet has c_e(0)=2 and c_e(2)=0, but treating its two exposed paths as one cycle undercounts its true decomposition. A bow-tie plus a square on a two-edge scaffold path gives a concrete eight-vertex example with true count three and fictitious count two if those two paths are folded into one digon.

## Cactus scaffold: independent local choices on cycles

When H is a cactus (different simple cycles share at most one vertex), each used macro cycle must go once around one entire scaffold cycle. Hence k_e=0 on bridges, and on each scaffold cycle C the k_e all equal a common k. The exact formula separates completely:

    c(G) = Σ_(e a bridge) c_e(0) + Σ_(C a scaffold cycle) min_k [ k + Σ_(e∈C) c_e(k) ].

For instance, replace every edge of a scaffold triangle by a square with opposite ports. Keeping all square cycles local costs three. Cutting all three into two simple port paths each and routing two copies around the triangle costs just two, and the formula proves optimality. The tape-like state of this ring is the crossing multiplicity, not just its parity; choosing the smallest legal multiplicity independently is not generally optimal.

## A Hajós closure class, including mixed parity

Assume H is a connected simple cactus. An even packet is given a local decomposition within its Hajós bound. An odd packet has odd degree at both ports, no actual port edge, and is given a Hajós-size decomposition after adding one virtual port edge. No interior vertex can be odd. The parity support of odd packets is an even subgraph of H and hence a union of whole scaffold cycles; no bridge is odd.

Starting from the sum of the local decomposition bounds, an odd scaffold cycle of length ℓ saves ℓ−1 cycles: remove the virtual edges, then splice the ℓ opened local cycles into one crossing cycle. An all-even scaffold cycle saves ℓ−2 if each of its packets has a cycle through both ports in its supplied decomposition: split those cycles into two paths apiece and lift the two cyclic threads. Distinct scaffold cycles use disjoint packet edges, so these savings add even if they share a port.

If H has m vertices and q edges, with c scaffold cycles then q=m−1+c. If D is the total number of packet interiors, the sum of local bounds is at most floor((D+q)/2)=floor((|V(G)|−1+c)/2). Consequently it suffices that the realized savings pay

    floor((|V(G)|−1+c)/2) − floor((|V(G)|−1)/2).

This is at most ceil(c/2). In particular the Hajós bound holds if every all-even scaffold cycle is usable as above; fewer usable cycles can also suffice by the exact charge. No statement is made about general separators of size three or larger, nor about whether each even packet can be decomposed with a prescribed port-pair in the same cycle.

This was inspired by the archive’s [glued chessboard ring scaffolds](https://github.com/eliottcassidy2000/math/commit/ef1c5e80bf29692cd8ee1f30eb75762380ac13d9) and today’s CRT discussion about transporting local certificates without ignoring their boundary state. Here the entire interface profile is necessary, and the forbidden-digon example shows exactly where naive local accounting fails.

## Exact small replay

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
const D={cycle:{n:4,E:[[0,2],[2,1],[1,3],[3,0]]},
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
const checks=[
 check(ring,["cycle","cycle","cycle"],[[0,1,2]]),
 check(ring,["bow","cycle","cycle"],[[0,1,2]]),
 check(ring,["path","odd","path"],[[0,1,2]]),
 check(chain,["bow","cycle"],[]),
 check(double,["path","odd","path","cycle","cycle","cycle"],[[0,1,2],[3,4,5]])
];
return {F,checks};
})();
if(a.checks.map(x=>x.cycles).join()!=="2,2,2,3,4" || a.F.bow[0]!==2 || a.F.bow[2]!==0)
 throw Error("unexpected cycle partition");
console.log(a);
```
