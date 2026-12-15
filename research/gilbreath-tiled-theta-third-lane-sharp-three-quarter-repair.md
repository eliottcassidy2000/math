# The 12-position theta's third lane has sharp parallel repair constant 3/4

This sharpens the [5/8 obstruction](https://github.com/eliottcassidy2000/math/blob/1188c9e7817d67dace86997eea4bae647b3e71ab/research/gilbreath-balanced-theta-third-lane-parallel-obstruction.md) for the specific [12-position balanced theta](https://github.com/eliottcassidy2000/math/blob/ef1b3f469ccca5c4dcd9f2930cf275c1fe30ff37/research/gilbreath-balanced-theta-nonwrapping-dyadic-first-panel.md). The mechanism is a connected-component count after contracting a known reference, rather than a charge on individual query endpoints. Compare the atlas's [local edits vs. reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md).

Let N=12k+d be a power of two at least 16, with d=4 or 8. In lane C, let c be the number of internal cap vertices (1 or 2 respectively). Its t=4k+c+1 fault locations can be resolved by 3k+c fresh nonwrapping dyadic comparisons in one parallel batch, and no bank can use fewer than 3k, even allowing repeats. In particular the exact leading cost is 3t/4+O(1), not t/2. At N=512 this lane alone needs 126–128 repair reads, compared with the unrestricted 86.

## Count components, not endpoints

After the cycle syndrome identifies C, the other two lanes are error-free and give one gauge-fixed reference. Take the t boundary vertices in cyclic order: the t−1 internal sites of C and one reference representing both ends. A comparison whose two effective endpoints differ is an edge on this quotient. The discrepancy between the signatures of two fault locations is obtained by toggling the reads incident to each boundary site between those faults. It is zero precisely when the intervening nonempty proper cyclic interval is a union of selected-edge components. Constants from the already-known off-lane data cancel. Thus no valid repair graph can have a component that is itself a proper cyclic interval.

The internal vertices of the j-th full tile are 6,8,9,10 relative to its start 2+12j. Any selected-edge component avoiding the reference, the c caps and all k residue-10 positions is confined to the three consecutive sites 6,8,9 of a *single* tile. Indeed 6–9 always has displacement divisible by 3, identical residues in different tiles also have displacement divisible by 3, and the only powers of two with residue ±1 or ±2 modulo 12 are 1 and 2 respectively. Thus the only remaining physical edges are 6–8 and 8–9 within one tile, and every connected subset is an interval. This would give a collision. Consequently each component hits the marked set of k+c+1 sites (the residue-10 sites, caps and reference). The number of comparisons is at least t minus the number of components, hence at least 3k. More generally, any marked vertex set whose deletion leaves only induced chains of consecutive sites in the physical comparison graph gives this same counting bound.

## A fresh bank within two reads of the lower bound

On each tile read 8 against 10, and read both 6 and 9 against sites on the error-free lanes. Also read each internal cap against an error-free lane. The physical 8–10 chord has stride two and was not used in the first panel. The cross-to-reference reads can be stride 1, 2 or 4 by the outside-neighbor property of this panel: the six residues at signed displacements 1,2,4 cannot fit in the four residues of a single lane, with the two finite cap patterns checked below and in the first-panel proof. The other endpoint is not a theta hub or an internal vertex of C, so these reads are fresh.

In the comparison quotient the reference component contains each 6 and 9 and every cap. Each remaining component is a pair {8,10} straddling 9. Neither arc between the two vertices of any pair is free of reference vertices: one contains 9 and the other contains 6. Hence a nonempty interval avoiding the reference component cannot be a union of pairs; if an interval contains the entire reference component, take its complement. This proves separation of all fault locations. There are 3k+c comparisons. No bit from a repair answer is needed to pick another comparison in that batch.

This bound applies to this particular periodic layout, not to every physical theta. It does not establish a bound on actual integer prime gaps or Gilbreath's leading-one wall.

### Replay

```js
function T(N){if(N===4)return [[1,2],[1,3,2],[1,0,2]];if(N===8)return [[0,1,3,7],[0,2,6,7],[0,4,5,7]];const p=[[0,1,2,4],[3,5,7,11],[6,8,9,10]],left=[[1],[1],[1,0]],rc=N%12===4?[[1],[1,0],[1]]:[[2,1,5],[2,0,4],[2,3]],k=(N-N%12)/12;return p.map((a,i)=>[...left[i],...Array.from({length:k},(_,j)=>a.map(x=>2+12*j+x)).flat(),...[...rc[i]].reverse().map(x=>N-1-x)]);}

function bank(N){
 const P=T(N), A=P[2], I=new Map(A.slice(1,-1).map((x,i)=>[x,i+1])), first=new Set(P.flatMap(z=>z.slice(1).map((v,i)=>[Math.min(v,z[i]),Math.max(v,z[i])].join(","))));
 const k=(N-N%12)/12, F=new Set(), R=[];
 for(let j=0;j<k;j++){
  const s=2+12*j;
  for(let a of [6,8,9,10])F.add(s+a);
  R.push([s+8,s+10]);
 }
 for(let [x] of I)if(!F.has(x)||(x-2)%12===6||(x-2)%12===9){
  const y=[1,-1,2,-2,4,-4].map(d=>x+d).find(y=>y>=0&&y<N&&!A.includes(y));
  if(y===undefined)throw Error("no external port");
  R.push([x,y].sort((a,b)=>a-b));
 }
 if(R.length!==3*k+A.length-2-4*k || R.some(e=>first.has(e.join(","))))throw Error("not fresh");
 const seen=new Set();
 for(let q=0;q<A.length-1;q++){
  const sig=R.map(([a,b])=>+((I.has(a)&&I.get(a)>q)!==(I.has(b)&&I.get(b)>q))).join("");
  if(seen.has(sig))throw Error("collision "+N+","+q);
  seen.add(sig);
 }
 return [N,k,A.length-1,R.length];
}
for(let j=4;j<=12;j++) console.log(bank(2**j));
```
