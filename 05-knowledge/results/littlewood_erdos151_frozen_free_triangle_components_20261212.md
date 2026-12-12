# Free-triangle components localize frozen-star extension

The [independent frozen-edge 2-SAT test](https://github.com/eliottcassidy2000/math/commit/f1ffe3c1e0d3f0e4868fd9ffce5e1d529d3f1875) applies when the unpinned root H[U] is triangle-free. A free triangle does couple edge tests, but only along its three edges. Consequently **frozen-star extension is polynomial whenever the free triangles are pairwise edge-disjoint**, even if they share vertices and there are unboundedly many. More generally the exact test takes polynomial work times 3^b, where b is the largest number of free triangles in a component under edge-sharing (b=0 if there are none). The whole root need not be K4-free.

## Normal form and constraints

A root triangle with any frozen red wedge is already hit and receives no new red in the first stage. For each other root triangle, choose exactly one of its unpinned centers for a red wedge. Zero possible centers means failure, one is forced, two produce a bit, and three produce a three-way choice. Necessity follows by deleting unnecessary unfrozen wedges from any extension for the first stage. A fully pinned triple-red is impossible for frozen matchings, since each frozen star is a matching. The first-stage choices must avoid a red triangle at any star. Every such prohibition is “not all three specified wedges are red”, with forced and absent wedges substituted. First reject an all-fixed violated clause.

Use an auxiliary graph on the edges of H[U]: join the three edges of each free triangle into one component. Each two-center bit lives on its unpinned edge. Each three-center variable lives on the component of its free triangle. These are the only nonconstant variables.

Consider a red star-triangle at an unpinned center v, classifying its three neighboring spokes by their remote neighbors in U:
* Zero free neighbors: all three reds must be forced.
* One: the two optional wedges, if present, give two bits on the same edge from v to the free neighbor.
* Two: if the wedge joining the two free neighbors can be red, they and v form a free triangle. Both optional bits are then on edges of that triangle and in its component.
* Three: if the three wedges can all be red, their three free triangles at v share edges pairwise, hence all are in the same component.

A wedge already disallowed makes that clause vacuous. A pinned star cannot have a red triangle because its red wedges form a matching. This proves independence between components even when several components meet at the same root vertex.

Within a component enumerate all three-center choices, at most 3^b. After fixing them a surviving clause has at most two Boolean terms, because every triangle at a star on three neighbors has at most two pinned-free pairs. Therefore each branch is a 2-SAT instance, including unit clauses and possible outright contradictions. Keep any feasible branch in each component. If there are no free triangles, the auxiliary graph has isolated vertices and the test reduces to one 2-SAT instance per free edge.

## Completing empty stars

The resulting first-stage selector hits all root triangles. To hit a still-empty required unpinned star, a wedge is immediately blocked only when both other centers of its root triangle already carry reds there. These two reds must both be frozen: first-stage unfrozen reds occur singly on previously unhit triangles, and never on already-hit ones. The blocked pairs are disjoint among the neighbors of v, because a pinned neighbor's matching can use the spoke toward v at most once. Each empty star of degree at least three has at least two safe wedges. A degree-two star that is maximal has a private safe wedge, because its two neighbors are not joined.

Among these remaining choices, two wedges can conflict only if they complete the same root triangle with one existing red wedge. Such a pair is one resource, and every other wedge is its own private resource. Each shared resource is incident with at most two empty stars, while each star without a private resource is incident with at least two resources. Match private stars privately and apply Hall by counting incidences to match the rest. The selected single wedge per star creates no star triangle. This extends every feasible first-stage choice.

Thus the test handles arbitrary root size with graph algorithms when b is bounded. The obstruction is to retaining a specified frozen boundary, not an obstruction to unrestricted Erdős #151.

## Replay

This small replay tests the first-stage decomposition against a single global branch search, without 2-SAT, on every labeled root through five vertices and every pin set, using consecutive neighbor pairs for the frozen matchings. It also checks directly that no potentially active star clause crosses components. It returns 33,866 cases with 33,142 feasible. The polynomial completion is justified above rather than reimplemented here.

```js
function trial(n,edges,pin,R,split){
 const H=Array.from({length:n},()=>new Set),T=[],L=[]; for(const [v,w] of edges){H[v].add(w);H[w].add(v);}
 const key=(v,a,b)=>[v,Math.min(a,b),Math.max(a,b)].join(":");
 for(let v=0;v<n;v++)for(let w=v+1;w<n;w++)if(H[v].has(w))for(let z=w+1;z<n;z++)if(H[v].has(z)&&H[w].has(z)){
  const A=[v,w,z], W=[key(v,w,z),key(w,v,z),key(z,v,w)], free=A.map((x,i)=>pin>>x&1?-1:i).filter(i=>i>=0);
  if(W.some(w=>R.has(w)))continue;
  if(!free.length)return false;
  T.push({A:free.map(i=>A[i]),W:free.map(i=>W[i])});
 }
 for(let v=0;v<n;v++){const A=[...H[v]];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)L.push([key(v,A[i],A[j]),key(v,A[i],A[k]),key(v,A[j],A[k])]);}
 const base=new Set([...R,...T.filter(t=>t.A.length===1).flatMap(t=>t.W)]);
 if(L.some(A=>A.every(w=>base.has(w))))return false;
 const Q=T.filter(t=>t.A.length>=2), par=Q.map((_,i)=>i), owner=new Map, edge=(a,b)=>a+":"+b;
 const find=i=>par[i]===i?i:(par[i]=find(par[i]));
 Q.forEach(({A,W},i)=>{for(let j=0;j<A.length;j++)for(let k=j+1;k<A.length;k++){
  const e=edge(A[j],A[k]);if(owner.has(e))par[find(i)]=find(owner.get(e));else owner.set(e,i);
 }});
 const which=new Map(Q.flatMap((t,i)=>t.W.map(w=>[w,find(i)])));
 for(const A of L)if(A.every(w=>base.has(w)||which.has(w))&&new Set(A.filter(w=>which.has(w)).map(w=>which.get(w))).size>1)throw Error('cross-component clause');
 const parts=new Map;
 Q.forEach((t,i)=>{const j=split?find(i):0;if(!parts.has(j))parts.set(j,[]);parts.get(j).push(t);});
 for(const W of parts.values()){
 const opt=new Set(W.flatMap(t=>t.W)),local=L.filter(A=>A.some(w=>opt.has(w))&&A.every(w=>base.has(w)||opt.has(w)));
 const got=new Set(base);
 const solve=i=>{if(local.some(A=>A.every(w=>got.has(w))))return false;if(i===W.length)return true;
  for(const w of W[i].W){got.add(w);if(solve(i+1))return true;got.delete(w);}return false;};
 if(!solve(0))return false;
 }
 return true;
}
let cases=0, yes=0;
for(let n=1;n<=5;n++){
 const V=[...Array(n).keys()],E=V.flatMap(v=>V.slice(v+1).map(w=>[v,w]));
 for(let b=0;b<2**E.length;b++){
  const es=E.filter((_,i)=>b>>i&1);
  for(let pin=0;pin<2**n;pin++){
   const r=new Set();for(let v=0;v<n;v++)if(pin>>v&1){
    const nb=es.filter(e=>e.includes(v)).map(e=>e.find(w=>w!==v)).sort((a,b)=>a-b);
    for(let i=0;i+1<nb.length;i+=2)r.add([v,nb[i],nb[i+1]].join(":"));
   }
   const x=trial(n,es,pin,r,true),y=trial(n,es,pin,r,false);
   if(x!==y)throw Error(JSON.stringify({n,es,pin,r:[...r]}));cases++;yes+=x;
  }
 }
}
console.log({cases,yes});
```
