# The intrinsic Rule 30 peel has two permanent one-arc ambiguities

The [all-time intrinsic center theorem](https://github.com/eliottcassidy2000/math/blob/1a97fc3740893c775ef3dd44cc130403e0e2e481/research/rule30-bare-two-wing-intrinsic-center-all-depths.md) identifies every signed vertex in a perfect tournament. It cannot by itself correct one altered arc: **reversing 0→+1 or −2→−1 changes the labelled board but not its isomorphism type**. This holds at every t≥4. The first flip moves the decoded center to the old +1.

For 0 and +1, every negative vertex beats both (the first positive column is all ones), and both beat every other positive vertex. For −2 and −1, outside their own arc they have the same orientations on the negative wing and at 0, and the first two negative rows agree on all positive columns by the Rule 30 right-fringe parity identity. Thus each pair is a tournament module of two vertices: transposing its members changes only the one specified arc. The two transpositions are disjoint and generate a 4-board square whose orientation Hamming distances are exactly the two-bit Hamming distances. At least one independent vertex mark in each pair is necessary to defeat both all-time ambiguities. The potentially recoverable rim is a separate question.

## Exact one-flip check through row 96

At rows **5–96** these are exactly the invisible single flips. At row **4** reversing −3→−2 is invisible as well. In each case the unique relabeling is just the indicated swap. Here “invisible” means that flipping the arc of the exact physical board gives a graph isomorphic to that exact board. This does not classify all two-flip relabelings or arbitrary perturbed observations.

A candidate flip u→v must have d(u)=d(v)+1 or it would change the score multiset. A cross-wing flip not touching +2 leaves the physical 0 passing the intrinsic test and its two ordered wings unchanged: if the result were isomorphic the induced label map would be the identity, a contradiction. On the remaining flips, any isomorphic copy must have its center among the balanced vertices and satisfy the full all-time intrinsic test. Reconstruct the unique wing orders for each candidate and compare the resulting entire orientation matrix. This is exact and uses no graph isomorphism heuristic or parent scores.

## A general restriction on an invisible flip

If a permutation of a rigid tournament changes exactly one arc, it has **exactly one even vertex cycle**. To see this, each even vertex cycle of length 2k gives an orbit of k diametrically opposite unordered pairs; after traversing the orbit its ordered pair returns reversed. The number of flipped arcs on that orbit is odd. No other even vertex cycle can therefore be present. A permutation with only odd cycles has odd order and has even disagreement parity on every pair orbit, so it cannot work either.

Moreover the order of the permutation is exactly 2k. On every other unordered-pair orbit there is no flip, and on the exceptional orbit 2k steps cross the single mismatch twice, so the 2k-th power preserves the entire tournament. Rigidity makes that power the identity. In particular all odd vertex cycles have lengths dividing 2k, and any nontransposition invisible flip would need an even cycle of length at least four. This gives a way to focus an all-depth exclusion proof beyond the finite check.

## Replay

```js
function audit(L){
 const rows=[[1]],out=[];
 for(let t=1;t<=L;t++){const p=rows.at(-1);rows.push(Array.from({length:2*t+1},(_,j)=>(p[j-2]||0)^((p[j-1]||0)|(p[j]||0))));
 if(t<4)continue; const V=Array.from({length:2*t+1},(_,i)=>i-t);
 const raw=(i,j)=>i>j?1-raw(j,i):i===j?0:j<=0||i>=0?1:rows[Math.max(-i,j)][Math.max(-i,j)+i+j];
 const D=V.map(i=>Int8Array.from(V,j=>raw(i,j)));
 const A=(i,j)=>D[i+t][j+t];
 const score=new Map(V.map(i=>[i,V.reduce((s,j)=>s+A(i,j),0)])),found=[];
 for(const i of V)for(const j of V)if(A(i,j)&&score.get(i)===score.get(j)+1){
  if(Math.min(i,j)<0&&Math.max(i,j)>0&&Math.max(i,j)!==2)continue;
  const F=(a,b)=>((a===i&&b===j)||(a===j&&b===i))?1-A(a,b):A(a,b);
  const centers=V.filter(k=>(score.get(k)+(k===i?-1:k===j?1:0))===t);
  for(const k of centers){
   const left=V.filter(a=>a!==k&&F(a,k)),right=V.filter(a=>a!==k&&F(k,a));
   const sort=S=>{const deg=S.map(a=>[a,S.reduce((s,b)=>s+F(a,b),0)]);return new Set(deg.map(z=>z[1])).size===S.length?deg.sort((a,b)=>b[1]-a[1]).map(z=>z[0]):null;};
   const l=sort(left),r=sort(right);if(!l||!r||!l.every(x=>F(r[1],x)))continue;
   const m=[...l,k,...r];if(V.every((a,i)=>V.every((b,j)=>A(a,b)===F(m[i],m[j]))))found.push([i,j,V.filter((a,i)=>a!==m[i]).map(a=>[a,m[a+t]])]);
  }
 }out.push([t,found]);
 }return out;
}
for(const [t,z] of audit(96)){
 const pairs=t===4?[[-3,-2],[-2,-1],[0,1]]:[[-2,-1],[0,1]];
 if(JSON.stringify(z.map(([i,j])=>[i,j]))!==JSON.stringify(pairs)||
    z.some(([i,j,m])=>m.length!==2||!m.some(([x,y])=>x===i&&y===j)||!m.some(([x,y])=>x===j&&y===i)))throw Error(t);
}
```
