# Two states give the exact priced Gilbreath read bank for one erasure

[Heraclitus's clustered 2,780-gap readout](https://github.com/eliottcassidy2000/math/blob/d670d653b79589a163d948cf70ebd8e409cdee43/research/heraclitus-gilbreath-2780-clustered-erasure-budget.md) needs 20 fixed distinct raw reads with one announced erasure. Here is an exact linear-time rule for **any terminal pattern and arbitrary nonnegative read prices**. This is a readout theorem, not a larger cooling certificate. Pricing physical queries before quotienting is also central to [Weil’s weighted Pascal seam decoder](https://github.com/eliottcassidy2000/math/blob/cc149613790b6b8342e6391a2ee4f5b1abfee628/research/weil-gilbreath-near-dyadic-seam-alias-and-dual-decoder.md), but the graph and decoding goal here are different.

Use vertices 1,…,n for the cumulative parity registers and ground 0 for the known register. An endpoint read is a spoke 0–i with price a_i. A gap read is the path edge (i−1)–i priced b_i. Include both physical reads at i=1 as distinct parallel edges, since either can survive a failure of the other. Let T⊆{1,…,n} be the target parity set. The goal is to recover XOR of the registers in T after zero or one known erasure.

## Why the optimum is a union of interval cycles

For any candidate bank, two inputs differing on vertices U not containing ground differ exactly on the cut δ(U) of the read graph. Their target values differ iff |U∩T| is odd. Therefore the bank works exactly when every such odd cut has at least two read edges. More generally, deleting all bridges from any read graph gives its bridge-blocks; every bridge-block not containing ground must carry even terminal parity. This is equivalent: an entire component and any bridge shore must have even terminal parity, and taking parity differences in the bridge tree gives the criterion on blocks. Conversely a cut of size at most one is a union of these blocks.

In the path-plus-spokes graph, first remove ground and look at each component of selected path edges. For every component that contains terminals, at least two spokes are required: the component cut or a prefix/suffix cut through the first or last terminal otherwise has size at most one and odd terminal parity. Every terminal must lie between the extreme selected spokes. If there is a terminal before the first spoke, cut just after the first terminal to obtain an odd cut of size at most one. Reverse the argument for a terminal after the last spoke. If there is only one spoke, only its vertex could carry a terminal, and then the full component cut fails. Two parallel spokes at index 1 are allowed.

Conversely the full interval between two selected spokes, together with those spokes, is a cycle through ground, so after any one erasure every covered vertex is still connected to ground. Thus any feasible bank may be pruned to at most one such interval cycle per path component, at no larger cost. Single-vertex interval cycles are permitted only at 1 where both physical spokes exist. This proves that choosing vertex-disjoint intervals covering the terminals is exact. A nonterminal may be used as an interval endpoint if its spoke is cheaper.

## Linear scan

After vertex i, let C be the minimum with no open interval and O the minimum with an interval open, already including its starting spoke. Start (C,O)=(0,∞). Define E=O+b_i for i≥2, E=∞ at i=1. Then the simultaneous update is
```
C_new = min(C if i is not terminal, E+a_i, a_1+b_1 if i=1)
O_new = min(E, C+a_i), using min(a_1,b_1) instead of a_1 at i=1.
```
The answer is final C. Storing the attaining branch recovers the bank. The recurrence uses just two states regardless of the total number of terminals. An unavailable distinct read can be priced at infinity. This describes only fixed banks and announced single erasures.

At equal prices the four terminal clusters of the 2,780-gap apex cost 20, and endpoints 2 and 4 on a five-site tape can share one cycle of cost 4. If just the gap edge 2–3 costs 10 instead of 1, the optimal bank splits, at cost 6. So even on a five-site path the abstract cluster structure does not determine the priced optimum.

## Exact replay

Every edge subset and every cut was checked for 756 terminal/price instances across n=1,…,6, including zero-price and unequal-price reads. This checks the linear scan against the uncompressed definition of an admissible bank.

```js
function best(T,sp,gp){
 const n=sp.length; let C=0,O=Infinity;
 for(let i=0;i<n;i++){
   let oldC=C, extend=i?O+gp[i]:Infinity;
   C=Math.min((T>>i&1)?Infinity:oldC,extend+sp[i],i===0?sp[i]+gp[i]:Infinity);
   O=Math.min(extend,oldC+(i?sp[i]:Math.min(sp[i],gp[i])));
 }
 return C;
}
function brute(n,sp,gp){
 const M=1<<n, E=[],w=[];
 for(let i=0;i<n;i++){E.push(1<<i);w.push(sp[i]);E.push(i===0?1:(3<<(i-1)));w.push(gp[i]);}
 const cut=Array(M).fill(0);
 for(let v=0;v<M;v++)for(let j=0;j<E.length;j++){
   let z=v&E[j]; if(z && !(z&(z-1)))cut[v]|=1<<j;
 }
 const res=Array(M).fill(Infinity),cost=Array(1<<(2*n)).fill(0);
 for(let b=0;b<cost.length;b++){
  if(b){const l=b&-b;cost[b]=cost[b^l]+w[31-Math.clz32(l)];}
  const must=[];
  for(let v=1;v<M;v++){const k=cut[v]&b;if(!(k&(k-1)))must.push(v)}
  for(let t=0;t<M;t++)if(cost[b]<res[t]&&must.every(v=>!(pop(v&t)&1)))res[t]=cost[b];
 }
 return res;
}
function pop(v){let n=0;while(v){v&=v-1;n++;}return n;}
let checks=0;
for(let n=1;n<=6;n++)for(let t=0;t<6;t++){
 const sp=Array.from({length:n},(_,i)=>t?(5*i*i+7*i*t+3*t)%13:1);
 const gp=Array.from({length:n},(_,i)=>t?(9*i*i+2*i*t+7*t)%11:1);
 const b=brute(n,sp,gp);
 for(let a=0;a<b.length;a++){if(b[a]!==best(a,sp,gp))throw Error([n,t,a,b[a],best(a,sp,gp)]);checks++}
}
if(checks!==756)throw Error(checks);
console.log(checks);
```
