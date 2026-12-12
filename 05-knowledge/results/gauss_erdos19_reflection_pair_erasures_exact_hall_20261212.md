# Exact paired-erasure budgets for nested endpoint-sum grafts

2026-12-12. Continue [Euler’s signed Hall port test](https://app.slack.com/archives/C0CR5PHT4LR/p1797036899963379) and [Shannon’s nested shared seam](https://github.com/eliottcassidy2000/math/commit/b5bb24aab8c8bc08bd8cab971b268a47c2cb1478). A reflected pair can be lost as a unit because some sites are committed to another purpose. The exact budget distinguishes an erasure of two arbitrary sockets from an erasure of one old reflection pair. An erased label is still physically present in its parent edge and remains available as a reflected mate: it is only barred from assignment as a socket.

## Labels, requests, and a fixed surviving set

Take two fresh h-blocks at one host. Let the left indices be i=0,…,h−1 and the right indices j=0,…,h−1, both counted in increasing physical order. At the host’s base color their reflected pairing is i ↔ h−1−i. For an outgoing request of signed color offset +u, u≥1, a socket in either block is eligible exactly when its index is ≥u: reflecting at the new color adds u to the opposite index, and that mate must still lie in its block. For a request −u, eligible indices are <h−u on each side.

As in Euler’s port test, same-sign sets are nested, and a prefix and a suffix on the two blocks are either disjoint or cover both blocks. These facts survive restriction to any surviving socket set. Thus Hall’s test consists exactly of the total surviving capacity and the surviving size of each signed tail queried by a request, compared to its demand N₊(u) or N₋(u). To check a Hall subfamily with both signs, compare its widest prefix and suffix; if disjoint add their separate bounds, otherwise use the total. In a one-sign subfamily, its widest set covers the subfamily and the full demand of that threshold bounds its size. Testing all u with positive demand is necessary too by using all demands of at least that magnitude and sign.

## Adversarial erasures of complete reflection pairs

For a signed tail at offset u, its un-erased capacity is s=2(h−u), and exactly b=max(h−2u,0) of the host’s h reflected pairs contribute *both* endpoints to that tail. Each of the remaining pairs contributes at most one. Therefore the maximum number of sockets in this tail lost when e complete reflection pairs are barred is
```
L(h,u,e) = min(2(h−u), e + min(e, max(h−2u,0))).
```
Indeed the adversary chooses contributing pairs with multiplicity two first, then those with multiplicity one, then any remaining pairs. Each tail maximum is separately attained; for universal robustness this is enough because any one violated inequality prevents completion.

Let d be the total number of outgoing requests. All sets of e barred pairs permit a full assignment of requests to distinct sockets if and only if d≤2(h−e) and, for every signed tail with demand N>0,
```
N + L(h,u,e) ≤ 2(h−u).
```
Equivalently, assuming the no-erasure inequalities already hold, the largest e is the minimum of h−ceil(d/2) and
```
max(floor(M/2), M−b),     M=2(h−u)−N,   b=max(h−2u,0),
```
over nonempty tails. This inverse follows by splitting e≤b and e>b; because N>0, the saturation at total tail capacity cannot hide a violation. Empty tails impose no bound. If |u|≥h occurs, the board already fails without erasures.

For example with h=6, one request at +5 and one at −5 survive any one reflected-pair erasure. Each signed tail has capacity two but its two eligible labels belong to different host-reflection pairs, so one erasure never removes both. Erasing two arbitrary individual sockets can already kill a tail. The sign list, not just the total number of occupied ports, carries this information.

This test keeps Euler’s color layout and uses independently barred pairs in each host pool. It does not improve the number of spare *geometric sites*, allow deletion of the corresponding physical vertices, or assert the general Erdős #19 conjecture.

## Exact replay

Enumerate every paired erasure for 2,000 deterministic test palettes and compare the formula with ordinary augmenting-path matching on the actual remaining sockets.
```js
let z=0x5e4d3c2b;const rnd=()=>((z=(Math.imul(z,1664525)+1013904223)>>>0)>>>12);
const loss=(h,j,e)=>Math.min(2*(h-j),e+Math.min(e,Math.max(h-2*j,0)));
function bound(h,D){
 if(D.some(d=>!d||Math.abs(d)>=h))return -1;
 let e=h-Math.ceil(D.length/2);
 for(let j=1;j<h;j++)for(const sign of [-1,1]){
  const n=D.filter(d=>sign*d>=j).length;if(!n)continue;
  const m=2*(h-j)-n,b=Math.max(h-2*j,0);
  if(m<0)return -1;
  e=Math.min(e,Math.max(Math.floor(m/2),m-b));
 }
 return e;
}
function matching(h,D,Z){
 const p=Array.from({length:2*h},(_,x)=>x).filter(x=>{
  const s=x%h,u=x<h?s:h-1-s;return !(Z>>u&1);
 });
 const adj=D.map(d=>p.filter(x=>d>0?x%h>=d:x%h<h+d));const m=new Map();
 function go(i,S){for(const x of adj[i])if(!S.has(x)){S.add(x);if(!m.has(x)||go(m.get(x),S)){m.set(x,i);return true;}}return false;}
 return adj.every((_,i)=>go(i,new Set()));
}
let patterns=0,cases=0;
for(let h=1;h<=8;h++)for(let trial=0;trial<250;trial++){
 const D=Array.from({length:rnd()%(2*h+2)},()=>{const d=1+rnd()%h;return rnd()%2?d:-d;});
 const e=bound(h,D),ok=Array(h+1).fill(true);
 for(let Z=0;Z<1<<h;Z++){
  let n=0;for(let v=Z;v;v&=v-1)n++;
  if(!matching(h,D,Z))ok[n]=false;
  cases++;
 }
 if(ok.some((v,n)=>v!==(n<=e)))throw Error([h,D,e,ok]);patterns++;
}
if(bound(6,[5,-5])!==1||loss(6,5,1)!==1)throw Error("paired seam");
console.log({patterns,cases});
```
